/**
 * @file module_pruning.hpp
 * @brief Storage-independent pruning through the high-level Module API.
 *
 * Existing R2 entry points delegate here; coordinate and grid matrices use the same
 * iteration without accessing degree storage or matrix columns directly.
 */
#pragma once

#include "types.hpp"
#include "epsilon.hpp"
#include "progress.hpp"
#include "pruning_options.hpp"
#include "pruning_generators.hpp"
#include <grlina/hom_interface.hpp>
#include <grlina/storage/csc.hpp>
#include <grlina/matrices/grid.hpp>
#include <grlina/matrices/coord.hpp>
#include <cmath>
#include <atomic>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <grlina/matrices/matrix_algorithms.hpp>

namespace stable_decomposition {

// Grid matrices distinguish geometric shifts from stored index degrees.
template <typename Matrix>
auto diagonal_translation(const Matrix&, double amount) ->
    typename Matrix::degree_type {
    using Degree = typename Matrix::degree_type;
    using Scalar = typename Degree::value_type;
    if constexpr (std::is_integral_v<Scalar>) {
        if (std::trunc(amount) != amount ||
            static_cast<long double>(amount) < std::numeric_limits<Scalar>::lowest() ||
            static_cast<long double>(amount) > std::numeric_limits<Scalar>::max())
            throw std::invalid_argument(
                "Pruning shift cannot be represented by the grid scalar type");
    }
    Degree result{};
    result.fill(static_cast<Scalar>(amount));
    return result;
}

// Mutating pruning runs on vector columns; public CSC objects are packed only
// at the boundary, retaining their physical degrees and resolution maps.
template <typename Matrix>
inline constexpr bool editable_conversion_required =
    std::is_same_v<graded_linalg::matrix_storage_t<Matrix>,
                   graded_linalg::CSCStorage<graded_linalg::matrix_index_t<Matrix>>>;

template <class Storage, class Matrix>
auto convert_matrix_storage(const Matrix& matrix) {
    using Index = graded_linalg::matrix_index_t<Matrix>;
    using Degree = typename Matrix::degree_type;
    using Scalar = typename Degree::value_type;
    constexpr auto dimension = std::tuple_size<Degree>::value;
    using Result = std::conditional_t<graded_linalg::matrix_grid_backed_v<Matrix>,
        graded_linalg::GridGradedSparseMatrix<Scalar, dimension, Index, Storage>,
        std::conditional_t<std::is_same_v<Matrix,
            graded_linalg::R2GradedSparseMatrix<Index, graded_linalg::matrix_storage_t<Matrix>>>,
            graded_linalg::R2GradedSparseMatrix<Index, Storage>,
            graded_linalg::CoordGradedSparseMatrix<Scalar, dimension, Index, void, Storage>>>;
    graded_linalg::array<Index> columns;
    columns.reserve(matrix.get_num_cols());
    for (Index i = 0; i < matrix.get_num_cols(); ++i)
        columns.push_back(matrix.get_col(i));
    Result result(matrix.get_num_cols(), matrix.get_num_rows());
    result.assign_data(columns);
    result.col_degrees = matrix.col_degrees;
    result.row_degrees = matrix.row_degrees;
    if constexpr (graded_linalg::matrix_grid_backed_v<Matrix>) result.grid_ = matrix.grid_;
    result.compatibly_sorted = matrix.compatibly_sorted;
    result.is_identity = matrix.is_identity;
    return result;
}

template <class Storage, class Matrix>
auto convert_module_storage(const graded_linalg::Module<Matrix>& module) {
    using ResultMatrix = decltype(convert_matrix_storage<Storage>(module.presentation()));
    auto convert_complex = [](const auto& complex) {
        graded_linalg::vec<ResultMatrix> maps;
        for (const auto& map : complex.differentials())
            maps.push_back(convert_matrix_storage<Storage>(map));
        return graded_linalg::ChainComplex<ResultMatrix>(std::move(maps));
    };
    auto result = graded_linalg::Module<ResultMatrix>::from_projective_resolution(
        convert_complex(module.proj_res_),
        module.res_complete_
            ? graded_linalg::ResolutionCompleteness::complete
            : graded_linalg::ResolutionCompleteness::truncated);
    result.inj_res_ = convert_complex(module.inj_res_);
    return result;
}

/** Return the canonical shift, the I map family, and the K map family.
 * Without composition selection, the I family is used for both loops and
 * the separate K family is left empty. Statistics are written only to profile.
 */
template <typename Matrix>
std::tuple<graded_linalg::Homomorphism<Matrix>,
           PruningMapFamily<Matrix>, PruningMapFamily<Matrix>>
prepare_pruning_pair(const graded_linalg::Module<Matrix>& X,
                     const typename Matrix::degree_type& epsilon,
                     PruningProfile* profile,
                     const PruningOptions& options) {
    const auto eps_vec = pruning_shift(epsilon);
    graded_linalg::Homomorphism<Matrix> eta_X =
        graded_linalg::Homomorphism<Matrix>::canonical_shift(X, eps_vec);

    std::pair<PruningCoefficients, PruningCoefficients> families;
    {
        PruningTimer timer(profile, &PruningProfile::basis);
        families = timed_with_progress(!options.thm32 ? "End_d" : "End_d/0", [&] {
            if (options.composition_enabled())
                return pruning_composition_coefficients(eta_X, eps_vec, options.effective_hom_algorithm(), profile,
                    !options.thm32, options.composition_budget, options.q_direct, options.threads);

            auto source = eta_X.domain()->presentation();
            source.compute_rows_forward();
            // The direct A-1/2 quotient needs no separate End_0 basis. Only
            // the older two-solve control needs E when composition is off.
            const bool two_solve = options.thm32 && !options.q_direct;
            auto solve_end = [&](int workers) {
                return measure(profile, &PruningProfile::end0, [&] {
                    return graded_linalg::hom_space_coefficients(source, source, options.effective_hom_algorithm(), false, workers);
                });
            };
            auto pending = two_solve && options.threads > 1 ? std::async(std::launch::async, [&] {
                return solve_end(options.threads / 2);
            }) : std::future<PruningCoefficients>{};
            auto end = two_solve && !pending.valid() ? solve_end(1) : PruningCoefficients(0, 0);
            auto quotient = measure(profile, &PruningProfile::hom_quotient, [&] {
                if (!options.thm32)
                    return graded_linalg::EndQuotientCoefficients<PruningCoefficients>{
                        graded_linalg::hom_space_coefficients(source, eta_X.target()->presentation(), options.effective_hom_algorithm(), false, options.threads),
                        PruningCoefficients(0, 0)};
                if (options.q_direct)
                    return graded_linalg::End_d_0_coefficients(eta_X, options.effective_hom_algorithm(), options.threads);
                auto H = graded_linalg::hom_space_coefficients(source, eta_X.target()->presentation(),
                    options.effective_hom_algorithm(), false, options.threads - options.threads / 2);
                if (pending.valid()) end = pending.get();
                auto W = end;
                graded_linalg::MapCoefficientContext<Matrix>(source, eta_X.target()->presentation(), options.threads)
                    .normalize(W, options.threads);
                graded_linalg::reduce_quotient_in_place(W, H, options.threads);
                return graded_linalg::EndQuotientCoefficients<PruningCoefficients>{std::move(H), std::move(W)};
            });
            if (profile) {
                profile->original_maps = quotient.quotient.get_num_cols();
                profile->quotient_dimension = !options.thm32 ? 0 : quotient.quotient.get_num_cols();
                profile->end_dimension = end.get_num_cols();
                profile->shift_image_dimension = quotient.subspace.get_num_cols();
                profile->hom_dimension = quotient.quotient.get_num_cols() + quotient.subspace.get_num_cols();
                profile->i_maps = profile->k_maps = quotient.quotient.get_num_cols();
            }
            return std::make_pair(std::move(quotient.quotient), PruningCoefficients(0, 0));
        });
    }

    auto maps = measure(profile, &PruningProfile::map_lifts, [&] { return std::make_pair(
        PruningMapFamily<Matrix>(std::move(families.first), eta_X.domain(), eta_X.target()),
        PruningMapFamily<Matrix>(std::move(families.second), eta_X.domain(), eta_X.target())); });
    return {std::move(eta_X), std::move(maps.first), std::move(maps.second)};
}

// Snapshot the budget before launching a parallel stage. Only the owning phase
// updates its profile field; donating workers changes just the shared atomic.
inline int pruning_available_threads(int initial, const std::atomic<int>* budget,
                                    PruningProfile* profile, int PruningProfile::* maximum) {
    const int threads = budget ? budget->load(std::memory_order_relaxed) : initial;
    if (profile) profile->*maximum = std::max(profile->*maximum, threads);
    return threads;
}

/** Shrink I by repeated intersections until a full pass leaves it unchanged. */
template <typename Matrix, class MapFamily>
std::pair<graded_linalg::Submodule<Matrix>, int>
compute_pruning_i(const graded_linalg::Homomorphism<Matrix>& eta_X,
                  const MapFamily& B_I,
                  PruningProfile* profile,
                  const PruningOptions& options, bool progress = true,
                  std::ostream* restriction_trace = nullptr, bool time_steps = false,
                  const std::atomic<int>* thread_budget = nullptr) {
    using Submodule = graded_linalg::Submodule<Matrix>;
    using Hom = graded_linalg::Homomorphism<Matrix>;
    if (options.threads < 1) throw std::invalid_argument("Thread count must be positive");
    auto available_threads = [&] {
        return pruning_available_threads(options.threads, thread_budget, profile,
                                         &PruningProfile::i_thread_budget_max);
    };
    Submodule I = eta_X.domain()->whole_submodule();
    int iteration_I = 0;
    record_pruning_generators(profile, "I", "initial", 0, 0, I.num_of_gens());
    PruningTimer phase(profile, &PruningProfile::i_phase);
    auto shifted_image = [&] {
        return measure(profile, &PruningProfile::i_shift, [&] {
            return eta_X.image(I, false);
        });
    };
    for (;;) {
        std::size_t counter = 0;
        iteration_I++;
        if (profile)
            ++profile->i_iterations;
        const Submodule I_ = I;
        auto J = shifted_image();
        record_pruning_generators(profile, "J", "raw",
                                  iteration_I, 0, J.num_of_gens());
        std::optional<Matrix> target_generators;
        auto prepare_target = [&] {
            target_generators = measure(profile, &PruningProfile::i_target_prepare, [&] {
                auto combined = eta_X.target()->presentation();
                combined.append_matrix(J.generator_map().generator_lift());
                if (options.i_target_reuse)
                    return pruning_reduce_target(std::move(combined));
                return combined;
            });
        };
        if ((options.restrict_maps || options.i_target_reuse) && !B_I.empty())
            prepare_target();
        std::vector<std::size_t> selected_I;
        PruningTiming restriction_timing;
        if (options.restrict_maps) {
            selected_I = measure(profile, &PruningProfile::i_adaptive_restriction, [&] {
                PruningTimer timer(time_steps || (profile && profile->trace_restriction) ? &restriction_timing : nullptr);
                if (B_I.empty()) return std::vector<std::size_t>{};
                // Select using the pass-start I and J in both update modes.
                // Skipped constraints are reconsidered next pass; at convergence
                // I and J did not change, so this family certifies every constraint.
                return pruning_adaptive_restriction(B_I, I_.generator_map().generator_lift(),
                    *target_generators, available_threads(), thread_budget);
            });
        } else {
            selected_I.resize(B_I.size());
            std::iota(selected_I.begin(), selected_I.end(), std::size_t(0));
        }
        if (profile) {
            profile->i_restriction_candidates += B_I.size();
            profile->i_restriction_kept += selected_I.size();
            profile->i_restriction_max = std::max(profile->i_restriction_max, selected_I.size());
        }
        if (restriction_trace) {
            *restriction_trace << "restriction\tI\t" << iteration_I << '\t'
                               << B_I.size() << '\t' << selected_I.size();
            if (time_steps) *restriction_trace << '\t' << restriction_timing.seconds;
            *restriction_trace << '\n' << std::flush;
        }
        if (profile && profile->trace_restriction)
            profile->trace_restriction("I", iteration_I, B_I.size(), selected_I.size(), restriction_timing.seconds);
        auto finish_reduction = [&](Submodule& current, PruningProfile* timing, bool& pending) {
            if (!pending) return;
            measure(timing, &PruningProfile::i_reduce, [&] {
                current.minimize_generators(false, true);
            });
            pending = false;
            record_pruning_generators(timing, "I", "reduced", iteration_I, 0, current.num_of_gens());
        };
        auto apply_constraint = [&](Submodule& current, std::size_t map_index, PruningProfile* timing,
                                    std::size_t& reduced_size, bool& pending) {
            decltype(auto) f = measure(timing, &PruningProfile::i_map_lifts,
                [&]() -> decltype(auto) { return B_I[map_index]; });
            // IPreInt uses G((fG)^-1(J)); the off path forms f^-1(J) in X,
            // minimizes that ambient preimage, then intersects it with I.
            auto next_I = [&] {
                auto map = measure(timing, &PruningProfile::i_image, [&] {
                    return options.i_pre_int
                        ? f.generator_lift() * current.generator_map().generator_lift()
                        : f.generator_lift();
                });
                auto inverse = measure(timing, &PruningProfile::i_preimage, [&] {
                    if (options.i_target_reuse)
                        return pruning_preimage_with_target(map, *target_generators, options.proj_solve);
                    return graded_linalg::inverse_image_generators(map, f.target()->presentation(),
                        J.generator_map().generator_lift(), options.proj_solve, true);
                });
                if (options.i_pre_int)
                    return measure(timing, &PruningProfile::i_image, [&] {
                        return Submodule(current.parent(), current.generator_map().generator_lift() * inverse);
                    });
                Submodule ambient(current.parent(), std::move(inverse));
                return measure(timing, &PruningProfile::i_intersection, [&] {
                    ambient.minimize_generators(true, true);
                    return current.intersection(ambient, false, options.proj_solve, true);
                });
            }();
            record_pruning_generators(timing, "I", "raw", iteration_I, map_index + 1, next_I.num_of_gens());
            if (options.i_reduce_batch) {
                measure(timing, &PruningProfile::i_cleanup, [&] { next_I.reduce_generators_lazy(); });
                pending = true;
                // Redundant generators are valid for the next preimage solve.
                // Bound their growth relative to this worker's last exact cleanup.
                if (next_I.num_of_gens() >= 2 * std::max<std::size_t>(1, reduced_size)) {
                    finish_reduction(next_I, timing, pending);
                    reduced_size = next_I.num_of_gens();
                }
            } else {
                measure(timing, &PruningProfile::i_reduce, [&] {
                    next_I.minimize_generators(true, true);
                });
            }
            const bool changed = options.i_fast && !pruning_same_generators(
                current.generator_map().generator_lift(), next_I.generator_map().generator_lift());
            current = std::move(next_I);
            record_pruning_generators(timing, "I", pending ? "cleaned" : "reduced",
                                      iteration_I, map_index + 1, current.num_of_gens());
            return changed;
        };
        const int threads = available_threads();
        if (!options.i_fast && threads > 1 && selected_I.size() > 1) {
            const auto workers = std::min(selected_I.size(), static_cast<std::size_t>(threads));
            std::vector<Submodule> partial(workers, I_);
            std::vector<PruningProfile> timings(workers);
            for (auto& timing : timings) if (profile) {
                timing.trace_step = profile->trace_step;
                timing.trace_generators = profile->trace_generators;
            }
            // Fixed J makes each group independent. Each worker shrinks its own
            // copy of pass-start I; intersection enforces every group's constraints.
            graded_linalg::parallel_for(workers, threads, [&](std::size_t worker) {
                const auto begin = selected_I.size() * worker / workers;
                const auto end = selected_I.size() * (worker + 1) / workers;
                std::size_t reduced_size = partial[worker].num_of_gens();
                bool pending = false;
                for (auto j = begin; j < end; ++j)
                    apply_constraint(partial[worker], selected_I[j], profile ? &timings[worker] : nullptr,
                                     reduced_size, pending);
                finish_reduction(partial[worker], profile ? &timings[worker] : nullptr, pending);
            });
            // Merge statistics after joining: timer counters are never shared by workers.
            if (profile) for (const auto& timing : timings)
                for (auto field : {&PruningProfile::i_image, &PruningProfile::i_preimage,
                                   &PruningProfile::i_intersection,
                                   &PruningProfile::i_reduce, &PruningProfile::i_cleanup,
                                   &PruningProfile::i_map_lifts}) {
                    (profile->*field).calls += (timing.*field).calls;
                    (profile->*field).seconds += (timing.*field).seconds;
                }
            I = std::move(partial.front());
            for (std::size_t worker = 1; worker < workers; ++worker) {
                if (pruning_same_generators(I.generator_map().generator_lift(),
                                           partial[worker].generator_map().generator_lift())) continue;
                I = measure(profile, &PruningProfile::i_intersection, [&] {
                    auto merged = I.intersection(partial[worker], false, options.proj_solve, true);
                    measure(profile, &PruningProfile::i_merge_reduce, [&] { merged.minimize_generators(true, true); });
                    return merged;
                });
            }
        } else {
            bool target_changed = false;
            std::size_t reduced_size = I.num_of_gens();
            bool pending = false;
            for (auto map_index : selected_I) {
                ++counter;
                if (progress && (counter == 1 ||
                    counter * 100 / selected_I.size() != (counter - 1) * 100 / selected_I.size()))
                    print_progress(iteration_I, counter, selected_I.size());
                if (options.i_fast && target_changed) {
                    J = shifted_image();
                    record_pruning_generators(profile, "J", "raw",
                                              iteration_I, map_index + 1, J.num_of_gens());
                    if (options.i_target_reuse) prepare_target();
                }
                target_changed = apply_constraint(I, map_index, profile, reduced_size, pending);
            }
            finish_reduction(I, profile, pending);
        }
        record_pruning_generators(profile, "I", "pass_end", iteration_I, 0, I.num_of_gens());
        if (progress) std::cout << std::endl;
        // I decreases, so only the reverse containment needs checking.
        if (measure(profile, &PruningProfile::i_equal, [&] {
                return I.contains(I_);
            }))
            break;
    }
    record_pruning_generators(profile, "I", "final", iteration_I, 0, I.num_of_gens());
    return {std::move(I), iteration_I};
}

/** Grow K by repeated sums and preimages until a full pass leaves it unchanged. */
template <typename Matrix, class MapFamily>
std::pair<graded_linalg::Submodule<Matrix>, int>
compute_pruning_k(const graded_linalg::Homomorphism<Matrix>& eta_X,
                  const MapFamily& B_K,
                  PruningProfile* profile,
                  const PruningOptions& options, bool progress = true,
                  std::ostream* restriction_trace = nullptr, bool time_steps = false,
                  const std::atomic<int>* thread_budget = nullptr) {
    using Submodule = graded_linalg::Submodule<Matrix>;
    using Hom = graded_linalg::Homomorphism<Matrix>;
    if (options.threads < 1) throw std::invalid_argument("Thread count must be positive");
    if (options.k_selection != "auto" && options.k_selection != "always" && options.k_selection != "never")
        throw std::invalid_argument("K selection must be auto, always, or never");
    const bool automatic_selection = options.k_selection == "auto";
    bool select_maps = options.restrict_maps && options.k_selection != "never";
    auto available_threads = [&] {
        return pruning_available_threads(options.threads, thread_budget, profile,
                                         &PruningProfile::k_thread_budget_max);
    };
    Submodule K = eta_X.domain()->zero_submodule();
    int iteration_K = 0;
    record_pruning_generators(profile, "K", "initial", 0, 0, K.num_of_gens());

    PruningTimer phase(profile, &PruningProfile::k_phase);
    for (;;) {
        std::size_t counter = 0;
        iteration_K++;
        if (profile)
            ++profile->k_iterations;
        const Submodule K_ = K;
        auto L = measure(profile, &PruningProfile::k_image, [&] {
            return measure(profile, &PruningProfile::k_shift, [&] {
                auto image = eta_X.image(K, false, true);
                measure(profile, &PruningProfile::k_shift_reduce, [&] { image.minimize_generators(true, true); });
                return image;
            });
        });
        record_pruning_generators(profile, "L", "reduced", iteration_K, 0, L.num_of_gens());
        std::vector<std::size_t> selected_K;
        PruningTiming restriction_timing;
        if (select_maps) {
            selected_K = measure(profile, &PruningProfile::k_adaptive_restriction, [&] {
                PruningTimer timer(automatic_selection || time_steps || (profile && profile->trace_restriction) ? &restriction_timing : nullptr);
                auto target = eta_X.target()->presentation();
                target.append_matrix(L.generator_map().generator_lift());
                return pruning_adaptive_restriction(B_K, K.generator_map().generator_lift(),
                    target, available_threads(), thread_budget);
            });
        } else {
            selected_K.resize(B_K.size());
            std::iota(selected_K.begin(), selected_K.end(), std::size_t(0));
        }
        // Count the family actually visited, including full-family passes after
        // automatic selection stops. Timers still count only selector work.
        if (profile) {
            profile->k_restriction_candidates += B_K.size();
            profile->k_restriction_kept += selected_K.size();
            profile->k_restriction_max = std::max(profile->k_restriction_max, selected_K.size());
        }
        if (restriction_trace) {
            *restriction_trace << "restriction\tK\t" << iteration_K << '\t'
                               << B_K.size() << '\t' << selected_K.size();
            if (time_steps) *restriction_trace << '\t' << restriction_timing.seconds;
            *restriction_trace << '\n' << std::flush;
        }
        if (profile && profile->trace_restriction)
            profile->trace_restriction("K", iteration_K, B_K.size(), selected_K.size(), restriction_timing.seconds);
        // K and its initial image stay fixed. Each worker accumulates its own
        // image sum, keeping the existing bounded reductions within each group.
        auto accumulate_images = [&](Submodule& sum, std::size_t begin, std::size_t end,
                                     PruningProfile* timing, bool show_progress) {
            std::size_t pending = 0;
            const bool batched = options.k_filter || options.k_batch;
            auto accumulated = batched
                ? sum.generator_map().generator_lift() : Matrix{};
            PruningImageColumns<Matrix> columns;
            if (options.k_filter) columns.seed(accumulated);
            std::size_t current_map = 0;
            auto flush = [&] {
                sum = Submodule(sum.parent(), std::move(accumulated));
                measure(timing, &PruningProfile::k_reduce, [&] {
                    sum.minimize_generators(true, true);
                });
                record_pruning_generators(timing, "L", "reduced", iteration_K, current_map, sum.num_of_gens());
                accumulated = sum.generator_map().generator_lift();
                // The sum only grows within this pass, so old cache entries
                // remain valid after minimization; also index its new vectors.
                if (options.k_filter) columns.seed(accumulated);
                pending = 0;
            };
            for (auto j = begin; j < end; ++j) {
                const auto map_index = selected_K[j];
                current_map = map_index + 1;
                if (show_progress) {
                    ++counter;
                    if (counter == 1 || counter * 100 / selected_K.size() !=
                                        (counter - 1) * 100 / selected_K.size())
                        print_progress(iteration_K, counter, selected_K.size());
                }
                if (batched && K.num_of_gens() == 0) continue;
                decltype(auto) f = measure(timing, &PruningProfile::k_map_lifts,
                    [&]() -> decltype(auto) { return B_K[map_index]; });
                auto image = measure(timing, &PruningProfile::k_image, [&] {
                    return f.image(K, false, true);
                });
                if (batched) {
                    measure(timing, &PruningProfile::k_sum, [&] {
                        if (options.k_filter)
                            pending += columns.append(image.generator_map().generator_lift(), accumulated, timing);
                        else {
                            accumulated.append_matrix(image.generator_map().generator_lift());
                            ++pending;
                        }
                    });
                    record_pruning_generators(timing, "L", "raw", iteration_K, map_index + 1, accumulated.get_num_cols());
                    // Filtered mode budgets new columns, not mostly empty maps.
                    // Check after each image; one image can exceed the budget.
                    if (pending >= (options.k_filter ? 256u : 16u)) flush();
                } else {
                    sum = measure(timing, &PruningProfile::k_sum, [&] {
                        auto result = sum.sum(image, true, false);
                        measure(timing, &PruningProfile::k_sum_reduce, [&] { result.minimize_generators(true, true); });
                        return result;
                    });
                    record_pruning_generators(timing, "L", "reduced", iteration_K, map_index + 1, sum.num_of_gens());
                }
            }
            if (batched && pending) flush();
        };
        PruningTiming update_timing;
        measure(profile, &PruningProfile::k_updates, [&] {
            PruningTimer timer(automatic_selection ? &update_timing : nullptr);
            const int threads = available_threads();
            if (threads > 1 && selected_K.size() > 1 && K.num_of_gens() > 0) {
                const auto workers = std::min(selected_K.size(), static_cast<std::size_t>(threads));
                std::vector<Submodule> partial(workers, L);
                std::vector<PruningProfile> timings(workers);
                for (auto& timing : timings) if (profile) {
                    timing.trace_step = profile->trace_step;
                    timing.trace_generators = profile->trace_generators;
                }
                graded_linalg::parallel_for(workers, threads, [&](std::size_t worker) {
                    accumulate_images(partial[worker], selected_K.size() * worker / workers,
                        selected_K.size() * (worker + 1) / workers,
                        profile ? &timings[worker] : nullptr, false);
                });
                if (profile) for (const auto& timing : timings) {
                    for (auto field : {&PruningProfile::k_image, &PruningProfile::k_sum, &PruningProfile::k_reduce,
                                       &PruningProfile::k_map_lifts, &PruningProfile::k_sum_reduce}) {
                        (profile->*field).calls += (timing.*field).calls;
                        (profile->*field).seconds += (timing.*field).seconds;
                    }
                    for (auto field : {&PruningProfile::k_image_columns, &PruningProfile::k_zero_columns,
                                       &PruningProfile::k_duplicate_columns, &PruningProfile::k_retained_columns})
                        profile->*field += timing.*field;
                }
                L = std::move(partial.front());
                for (std::size_t worker = 1; worker < workers; ++worker) {
                    if (pruning_same_generators(L.generator_map().generator_lift(),
                                               partial[worker].generator_map().generator_lift())) continue;
                    // Fold reduced sums one at a time instead of storing one huge concatenation.
                    L = measure(profile, &PruningProfile::k_merge, [&] {
                        auto merged = L.sum(partial[worker], true, false);
                        measure(profile, &PruningProfile::k_merge_reduce, [&] { merged.minimize_generators(true, true); });
                        return merged;
                    });
                    record_pruning_generators(profile, "L", "reduced", iteration_K, 0, L.num_of_gens());
                }
            } else {
                accumulate_images(L, 0, selected_K.size(), profile, progress);
            }
        });
        // Compare selector cost with avoided image/sum work at the observed
        // per-map rate. This is a performance heuristic, never an algebraic skip.
        // Ignore K=0 and a fully redundant family: neither measures update cost.
        if (automatic_selection && select_maps && K.num_of_gens() > 0 && !selected_K.empty()) {
            const double avoided = update_timing.seconds *
                (B_K.size() - selected_K.size()) / selected_K.size();
            if (restriction_timing.seconds > avoided) {
                select_maps = false;
                if (profile) profile->k_selection_disabled_after_pass = iteration_K;
            }
        }
        // This implementation takes the preimage under eta_X rather than eta_I.
        // Consequently, K is represented as a submodule of X throughout the loop.
        K = measure(profile, &PruningProfile::k_preimage, [&] {
            auto result = eta_X.preimage(L, false, options.proj_solve, true);
            record_pruning_generators(profile, "K", "raw", iteration_K, 0, result.num_of_gens());
            measure(profile, &PruningProfile::k_preimage_reduce, [&] { result.minimize_generators(true, true); });
            record_pruning_generators(profile, "K", "reduced", iteration_K, 0, result.num_of_gens());
            return result;
        });
        record_pruning_generators(profile, "K", "pass_end", iteration_K, 0, K.num_of_gens());
        if (progress) std::cout << std::endl;
        // K increases: eta_X(K_) is included in L before taking its preimage.
        if (measure(profile, &PruningProfile::k_equal, [&] {
                return K_.contains(K);
            }))
            break;
    }
    record_pruning_generators(profile, "K", "final", iteration_K, 0, K.num_of_gens());
    return {std::move(K), iteration_K};
}

/** Coordinate and grid matrices share this high-level module algorithm.
 * profile optionally collects timing and operation counts; nullptr disables it.
 */
template <typename Matrix>
std::pair<graded_linalg::Submodule<Matrix>, graded_linalg::Submodule<Matrix>>
pruning_pair(const graded_linalg::Module<Matrix>& X,
             const typename Matrix::degree_type& epsilon,
             bool quick = false,
             PruningProfile* profile = nullptr,
             const PruningOptions& options = {}) {

    if (options.threads < 1) throw std::invalid_argument("Thread count must be positive");

    if constexpr (editable_conversion_required<Matrix>) {
        auto original = X.shared_from_this();
        using EditableStorage = graded_linalg::vec<graded_linalg::vec<graded_linalg::matrix_index_t<Matrix>>>;
        auto editable = convert_module_storage<EditableStorage>(X);
        auto parent = std::make_shared<const decltype(editable)>(std::move(editable));
        auto [I, K] =
            stable_decomposition::pruning_pair(*parent, epsilon, quick, profile, options);
        // Preserve the caller's exact parent identity. Pair results represent
        // embeddings; their optional presentation cache is computed on demand.
        return {graded_linalg::Submodule<Matrix>(
                    original,
                    convert_matrix_storage<graded_linalg::matrix_storage_t<Matrix>>(
                        I.generator_map().generator_lift())),
                graded_linalg::Submodule<Matrix>(
                    original,
                    convert_matrix_storage<graded_linalg::matrix_storage_t<Matrix>>(
                        K.generator_map().generator_lift()))};
    } else {

        (void)quick; // the high-level algorithm retains the existing ordinary iteration
        auto preparation = prepare_pruning_pair(X, epsilon, profile, options);
        const auto& eta_X = std::get<0>(preparation);
        const auto& B_I = std::get<1>(preparation);
        const auto& composition_k_maps = std::get<2>(preparation);
        const auto& B_K =
            options.composition_enabled() ? composition_k_maps : B_I;

        // Q = 0 imposes no I constraints, but K must still contain ker(eta).
        if (B_I.empty() && B_K.empty()) {
            auto I = X.whole_submodule();
            record_pruning_generators(profile, "I", "initial", 0, 0, I.num_of_gens());
            record_pruning_generators(profile, "K", "initial", 0, 0, 0);
            PruningTimer timer(profile, &PruningProfile::k_preimage);
            auto K = eta_X.kernel(false);
            record_pruning_generators(profile, "K", "raw", 0, 0, K.num_of_gens());
            K.minimize_generators();
            record_pruning_generators(profile, "K", "reduced", 0, 0, K.num_of_gens());
            record_pruning_generators(profile, "I", "final", 0, 0, I.num_of_gens());
            record_pruning_generators(profile, "K", "final", 0, 0, K.num_of_gens());
            return {std::move(I), std::move(K)};
        }

        auto phases = [&] {
            if (options.threads > 1) {
                auto i_options = options, k_options = options;
                k_options.threads = options.threads / 2;
                i_options.threads -= k_options.threads;
                std::atomic<int> i_budget{i_options.threads}, k_budget{k_options.threads};
                // Read-only parents/maps; I and K write disjoint profile fields.
                // A phase returns only after all its workers have joined. Donate
                // its budget to the sibling's next batch without oversubscribing.
                auto i = std::async(std::launch::async, [&] {
                    auto result = compute_pruning_i(eta_X, B_I, profile, i_options,
                        false, nullptr, false, &i_budget);
                    k_budget.store(options.threads, std::memory_order_relaxed);
                    return result;
                });
                auto k = compute_pruning_k(eta_X, B_K, profile, k_options,
                    false, nullptr, false, &k_budget);
                i_budget.store(options.threads, std::memory_order_relaxed);
                return std::make_pair(i.get(), std::move(k));
            }
            auto i = compute_pruning_i(eta_X, B_I, profile, options);
            auto k = compute_pruning_k(eta_X, B_K, profile, options);
            return std::make_pair(std::move(i), std::move(k));
        }();
        auto [I, iteration_I] = std::move(phases.first);
        auto [K, iteration_K] = std::move(phases.second);

        std::cout << iteration_I << " iterations for I, " << iteration_K << " iterations for K"
                  << std::endl;
        // The standard estimate counts fixed-target passes; a fast pass can
        // propagate several constraints and does not give the same bound.
        if (!options.i_fast) {
            auto bound = epsilon;
            for (auto& component : bound) component *= std::max(iteration_I, iteration_K);
            std::cout << "Output is " << format_epsilon(bound)
                      << "-interleaved with the input" << std::endl;
        }
        return {std::move(I), std::move(K)};
    }
}

template <typename Matrix>
graded_linalg::Module<Matrix> pruning(graded_linalg::Module<Matrix> X,
                                      const typename Matrix::degree_type& epsilon,
                                      bool quick = false,
                                      PruningProfile* profile = nullptr,
                                      const PruningOptions& options = {}) {
    if constexpr (editable_conversion_required<Matrix>) {
        using EditableStorage = graded_linalg::vec<graded_linalg::vec<graded_linalg::matrix_index_t<Matrix>>>;
        auto editable = convert_module_storage<EditableStorage>(X);
        auto result = stable_decomposition::pruning(
            std::move(editable), epsilon, quick, profile, options);
        return convert_module_storage<graded_linalg::matrix_storage_t<Matrix>>(result);
    } else {
        using Module = graded_linalg::Module<Matrix>;
        if (profile) {
            auto trace = std::move(profile->trace_step);
            auto generators = std::move(profile->trace_generators);
            auto restrictions = std::move(profile->trace_restriction);
            *profile = {};
            profile->trace_step = std::move(trace);
            profile->trace_generators = std::move(generators);
            profile->trace_restriction = std::move(restrictions);
        }
        PruningTimer total(profile, &PruningProfile::total);
        auto parent = std::make_shared<Module>(std::move(X));
        auto [I, K] = stable_decomposition::pruning_pair<Matrix>(*parent, epsilon, quick, profile, options);
        auto I_qK = measure(profile, &PruningProfile::quotient, [&I = I, &K = K] {
            return I.submodule_quotient(K);
        });
        measure(profile, &PruningProfile::presentation, [&] {
            I_qK.compute_presentation();
        });
        Module result = std::move(I_qK);
        measure(profile, &PruningProfile::minimize, [&] {
            result.minimize();
        });
        // Translate physical coordinates; grid indices alone do not encode epsilon.
        auto translation = epsilon;
        for (auto& component : translation) component = -component;
        result.shift(translation);
        return result;
    }
}

// Scalar overloads retain the diagonal API in any number of parameters.
template <typename Matrix>
auto prepare_pruning_pair(const graded_linalg::Module<Matrix>& X, double epsilon,
                          PruningProfile* profile, const PruningOptions& options) {
    (void)pruning_shift(epsilon);
    return prepare_pruning_pair(X, diagonal_translation(X.presentation(), epsilon), profile, options);
}
template <typename Matrix>
auto pruning_pair(const graded_linalg::Module<Matrix>& X, double epsilon, bool quick = false,
                  PruningProfile* profile = nullptr, const PruningOptions& options = {}) {
    (void)pruning_shift(epsilon);
    return stable_decomposition::pruning_pair(X, diagonal_translation(X.presentation(), epsilon), quick, profile, options);
}
template <typename Matrix>
auto pruning(graded_linalg::Module<Matrix> X, double epsilon, bool quick = false,
             PruningProfile* profile = nullptr, const PruningOptions& options = {}) {
    (void)pruning_shift(epsilon);
    const auto amount = diagonal_translation(X.presentation(), epsilon);
    return stable_decomposition::pruning(std::move(X), amount, quick, profile, options);
}
} // namespace stable_decomposition
