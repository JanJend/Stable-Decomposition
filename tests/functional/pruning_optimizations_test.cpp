// Independent switches preserve the pruning pair and output. The full-End
// control may visit extra passes when the quotient path returns immediately.
#define GRLINA_CSC_COMPILE_WARNINGS 0
#define GRLINA_CSC_RUNTIME_WARNINGS 0
#include "pruning.hpp"
#include <grlina/isomorphism_test.hpp>
#include <filesystem>
#include <iostream>
#include <random>
#include <stdexcept>

namespace sd = stable_decomposition;
namespace gl = graded_linalg;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

sd::PruningOptions options_for(unsigned mask) {
    sd::PruningOptions options;
    options.i_reduce_batch = false; // Per-map baseline for independent switch comparisons.
    options.threads = 1;
    options.proj_solve = mask & 1;
    options.k_batch = mask & 2;
    options.k_filter = mask & 512;
    options.thm32 = !(mask & 4);
    options.composition_generators = (mask & 8) || (mask & 64);
    options.composition_budget.nilpotent_reduction = mask & 8;
    options.composition_budget.e0_orbit = mask & 8; // Preserve the historical fixture masks.
    options.composition_budget.e0_broad_orbit = mask & 64;
    options.composition_budget.orbit_rounds = 12; // Exercise the opt-in orbit method independently of defaults.
    options.restrict_maps = mask & 16;
    options.i_target_reuse = mask & 32;
    options.q_direct = mask & 128;
    options.i_fast = mask & 256;
    return options;
}

template<class Matrix>
sd::Mat coordinate_matrix(const Matrix& matrix) {
    gl::array<int> columns;
    for (int j = 0; j < matrix.get_num_cols(); ++j) columns.push_back(matrix.get_col(j));
    return sd::Mat(matrix.get_num_cols(), matrix.get_num_rows(), columns,
                   gl::geometric_col_degrees(matrix), gl::geometric_row_degrees(matrix));
}

template<class Matrix>
void check_pruning(const Matrix& matrix, double epsilon, bool exhaustive = true) {
    using Module = gl::Module<Matrix>;
    auto parent = std::make_shared<const Module>(matrix);
    sd::PruningProfile baseline_profile;
    const auto baseline_pair = sd::pruning_pair(*parent, epsilon, false, &baseline_profile, options_for(0));
    const auto baseline = sd::pruning(Module(matrix), epsilon, false, nullptr, options_for(0));
    for (int threads : {1, 4}) for (bool fused : {false, true}) {
        sd::PruningOptions options;
        options.threads = threads;
        options.i_pre_int = fused;
        options.i_reduce_batch = true;
        const auto pair = sd::pruning_pair(*parent, epsilon, false, nullptr, options);
        require(pair.first.equals(baseline_pair.first) && pair.second.equals(baseline_pair.second),
                "Amortized I minimization changed the pruning pair");
        const auto result = sd::pruning(Module(matrix), epsilon, false, nullptr, options);
        require(gl::is_isomorphic(coordinate_matrix(baseline.presentation()),
                                 coordinate_matrix(result.presentation())),
                "Amortized I minimization changed the output module");
    }
    sd::PruningProfile serial_profile;
    sd::PruningOptions serial_options;
    serial_options.threads = 1;
    serial_options.k_selection = "always";
    const auto serial_pair = sd::pruning_pair(*parent, epsilon, false, &serial_profile, serial_options);
    for (int threads : {sd::PruningOptions{}.threads, 2, 3, 4}) {
        sd::PruningOptions options;
        options.threads = threads;
        options.k_selection = "always"; // This check compares operation counts across worker counts.
        sd::PruningProfile profile;
        const auto pair = sd::pruning_pair(*parent, epsilon, false, &profile, options);
        require(pair.first.equals(serial_pair.first) && pair.second.equals(serial_pair.second),
                "Parallel pruning changed I or K");
        require(pair.first.parent() == parent && pair.second.parent() == parent,
                "Parallel pruning changed parent identity");
        require(profile.i_iterations == serial_profile.i_iterations &&
                profile.k_iterations == serial_profile.k_iterations &&
                profile.i_restriction_candidates == serial_profile.i_restriction_candidates &&
                profile.k_restriction_candidates == serial_profile.k_restriction_candidates &&
                profile.i_restriction_kept == serial_profile.i_restriction_kept &&
                profile.k_restriction_kept == serial_profile.k_restriction_kept &&
                profile.k_preimage.calls == serial_profile.k_preimage.calls,
                "Parallel pruning changed iteration counts, restrictions or profiling counts");
        const auto result = sd::pruning(Module(matrix), epsilon, false, nullptr, options);
        require(gl::is_isomorphic(coordinate_matrix(baseline.presentation()),
                                 coordinate_matrix(result.presentation())),
                "Parallel pruning changed the output module");
        options.i_fast = true;
        const auto fast_pair = sd::pruning_pair(*parent, epsilon, false, nullptr, options);
        require(fast_pair.first.equals(serial_pair.first) && fast_pair.second.equals(serial_pair.second),
                "Fast I with automatic parallelism changed the pruning pair");
    }
    // All three Hom algorithms must feed the same pruning pair, including
    // the composition-generator branch which previously forced exactness.
    for (auto algorithm : {gl::HomAlgorithm::optimised, gl::HomAlgorithm::full_restriction, gl::HomAlgorithm::hom_exactness}) {
        for (bool composition : {false, true}) for (int threads : {1, 3}) {
            sd::PruningOptions options;
            options.hom_algorithm = algorithm;
            options.threads = threads;
            options.composition_generators = composition;
            const auto pair = sd::pruning_pair(*parent, epsilon, false, nullptr, options);
            require(pair.first.equals(baseline_pair.first) && pair.second.equals(baseline_pair.second),
                    "Hom algorithm changed the pruning pair");
        }
    }
    std::vector<unsigned> masks;
    if (exhaustive) {
        for (unsigned mask = 0; mask < 1024; ++mask) masks.push_back(mask);
    } else {
        // Larger inputs cover full-End/composition/adaptive/reuse combinations with
        // two kernel/batching settings; small fixtures cover all 1024 combinations.
        for (unsigned added = 0; added < 256; ++added)
            for (unsigned prior : {0u, 3u}) masks.push_back(prior | (added << 2));
    }
    for (unsigned mask : masks) {
        auto options = options_for(mask);
        options.threads = 1 + mask % 4;
        sd::PruningProfile profile;
        const auto pair = sd::pruning_pair(*parent, epsilon, false, &profile, options);
        require(pair.first.equals(baseline_pair.first), "I changed under an optimization");
        require(pair.second.equals(baseline_pair.second), "K changed under an optimization");
        if (options.thm32) {
            require(profile.k_iterations == baseline_profile.k_iterations, "K iteration counts changed");
            if (!options.i_fast)
                require(profile.i_iterations == baseline_profile.i_iterations, "Standard I iteration counts changed");
        }
        require(profile.i_restriction_kept <= profile.i_restriction_candidates &&
                profile.k_restriction_kept <= profile.k_restriction_candidates, "Adaptive restriction increased its family");
        const auto result = sd::pruning(Module(matrix), epsilon, false, nullptr, options);
        require(result.presentation().is_graded_matrix(), "Ungraded optimized result");
        require(gl::is_isomorphic(coordinate_matrix(baseline.presentation()),
                                   coordinate_matrix(result.presentation())), "Pruning output changed");
    }
}

void check_parallel_preparation() {
    auto parent = std::make_shared<const sd::Module>(sd::Mat(
        2, 4, {{0}, {1}}, {{3,3}, {4,4}}, {{0,0}, {1,0}, {0,1}, {2,2}}));
    for (auto algorithm : {gl::HomAlgorithm::optimised, gl::HomAlgorithm::full_restriction, gl::HomAlgorithm::hom_exactness})
    for (bool composition : {false, true}) for (bool single_solve : {false, true})
    for (bool full_end : {false, true}) {
        sd::PruningOptions options;
        options.threads = 1;
        options.hom_algorithm = algorithm;
        options.composition_generators = composition;
        options.q_direct = single_solve;
        options.thm32 = !(full_end);
        const auto serial = sd::prepare_pruning_pair(*parent, gl::r2degree{1,1}, nullptr, options);
        std::mutex mutex;
        std::condition_variable ready;
        bool end_started = false, quotient_started = false, overlapped = true;
        sd::PruningProfile profile;
        const bool separate_end = composition || (!full_end && !single_solve);
        if (separate_end) profile.trace_step = [&](auto field, bool completed, double) {
            if (completed || (field != &sd::PruningProfile::end0 && field != &sd::PruningProfile::hom_quotient)) return;
            std::unique_lock<std::mutex> lock(mutex);
            (field == &sd::PruningProfile::end0 ? end_started : quotient_started) = true;
            ready.notify_all();
            const bool together = ready.wait_for(lock, std::chrono::seconds(2), [&] { return end_started && quotient_started; });
            overlapped = overlapped && together;
        };
        auto compare = [&](const auto& a, const auto& b) {
            require(a.size() == b.size(), "Parallel preparation changed a map-family size");
            for (std::size_t j = 0; j < a.size(); ++j)
                require(a[j].generator_lift().data == b[j].generator_lift().data,
                        "Parallel preparation changed an ordered map");
        };
        for (int threads : {2, 3, 4}) {
            options.threads = threads;
            end_started = quotient_started = false;
            const auto parallel = sd::prepare_pruning_pair(*parent, gl::r2degree{1,1}, &profile, options);
            if (separate_end)
                require(overlapped && end_started && quotient_started, "End_0 and the Hom quotient did not overlap");
            compare(std::get<1>(serial), std::get<1>(parallel));
            compare(std::get<2>(serial), std::get<2>(parallel));
        }
    }
}

void check_i_target_updates() {
    // f sends e1 to e2, then g sends e0 to e1. With shift (2,2), the
    // updated target propagates both constraints in one pass instead of two.
    const gl::vec<gl::r2degree> births{{0,0}, {1,1}, {2,2}};
    auto parent = std::make_shared<const sd::Module>(sd::Mat(0, 3, {}, {}, births));
    const auto eta = sd::Hom::canonical_shift(parent, {2,2});
    const auto& shifted = eta.target()->presentation().row_degrees;
    const std::vector<sd::Hom> maps{
        sd::Hom(parent, eta.target(), sd::Mat(3, 3, {{}, {2}, {}}, births, shifted)),
        sd::Hom(parent, eta.target(), sd::Mat(3, 3, {{1}, {}, {}}, births, shifted))};
    const sd::Submodule expected(parent,
        sd::Mat(3, 3, {{0}, {1}, {2}}, {{2,2}, {2,2}, {2,2}}, births));
    for (bool fused : {false, true})
    for (bool adaptive : {false, true}) for (bool reuse : {false, true})
        for (bool projected : {false, true}) for (bool updated : {false, true})
        for (bool amortize : {false, true}) {
            auto options = options_for(0);
            options.i_pre_int = fused;
            options.restrict_maps = adaptive;
            options.i_target_reuse = reuse;
            options.proj_solve = projected;
            options.i_fast = updated;
            options.i_reduce_batch = amortize;
            const auto result = sd::compute_pruning_i(eta, maps, nullptr, options, false);
            require(result.first.equals(expected), "I target mode changed the stable submodule");
            require(result.second == (updated ? 2 : 3), "I target mode did not change pass propagation");
            if (!updated) for (int threads : {1, 2, 4}) {
                options.threads = threads;
                sd::PruningProfile timing;
                const auto parallel = sd::compute_pruning_i(eta, maps, &timing, options, false);
                require(parallel.first.equals(expected) && parallel.second == result.second,
                        "Independent constraint groups changed I or its fixed-target passes");
                require((amortize ? timing.i_cleanup.calls : timing.i_reduce.calls) == timing.i_preimage.calls &&
                        timing.i_preimage.calls > 0,
                        "Parallel I lost worker timings");
                if (threads == 1)
                    require((timing.i_intersection.calls == 0) == fused,
                            "IPreInt did not switch the separate intersection path");
                if (threads > 1 && !adaptive)
                    require(timing.i_intersection.calls > 0, "Parallel I did not merge different worker submodules");
            }
        }
    // Identity constraints leave I fixed. Fast I must reuse its image/target
    // while the changing-constraint case above still refreshes when necessary.
    auto free = std::make_shared<const sd::Module>(sd::Mat(0, 2, {}, {}, {{0,0}, {1,1}}));
    const auto shift = sd::Hom::canonical_shift(free, {2,2});
    std::vector<sd::Hom> identities(70, shift);
    auto options = options_for(0);
    options.i_fast = options.i_target_reuse = true;
    sd::PruningProfile profile;
    const auto fixed = sd::compute_pruning_i(shift, identities, &profile, options, false);
    require(fixed.second == 1 && fixed.first.equals(free->whole_submodule()), "Identity constraints changed I");
    require(profile.i_image.calls == 2 * identities.size() && profile.i_shift.calls == 1 &&
            profile.i_target_prepare.calls == 1,
            "Fast I refreshed an unchanged image or target");
    for (int threads : {1, 4}) {
        options.i_fast = false;
        options.threads = threads;
        options.i_reduce_batch = true;
        sd::PruningProfile amortized;
        const auto result = sd::compute_pruning_i(shift, identities, &amortized, options, false);
        require(result.second == fixed.second && result.first.equals(fixed.first),
                "Delayed I minimization changed identity constraints");
        require(amortized.i_cleanup.calls == identities.size() && amortized.i_reduce.calls == threads,
                "Delayed I minimization did not flush once per worker group");
    }
    // A staircase annihilator makes the first preimage grow from two to four
    // minimal generators. The growth guard must flush inside the pass, too.
    const gl::vec<gl::r2degree> growth_births{{0,0}, {1,1}};
    auto torsion = std::make_shared<const sd::Module>(sd::Mat(2, 2, {{1}, {1}},
        {{2,4}, {4,2}}, growth_births));
    const auto growth_shift = sd::Hom::canonical_shift(torsion, {2,2});
    const sd::Hom growth_map(torsion, growth_shift.target(),
        sd::Mat(2, 2, {{1}, {}}, growth_births, growth_shift.target()->presentation().row_degrees));
    const std::vector<sd::Hom> growth_maps(10, growth_map);
    auto growth_options = options_for(0);
    growth_options.i_reduce_batch = true;
    sd::PruningProfile growth_profile;
    const auto grown = sd::compute_pruning_i(growth_shift, growth_maps, &growth_profile, growth_options, false);
    const sd::Submodule growth_expected(torsion, sd::Mat(4, 2, {{1}, {0}, {0}, {0}},
        {{1,1}, {1,1}, {0,2}, {2,0}}, growth_births));
    require(grown.first.equals(growth_expected) && grown.second == 2,
            "Delayed I minimization changed a growing generator basis");
    require(growth_profile.i_reduce.calls == 3,
            "I growth guard did not minimize inside the pass and at both pass ends");
}

template<class Matrix>
void check_k_image_columns() {
    // The same support is born at comparable and incomparable degrees. A later
    // copy cannot erase an earlier generator, even across different grids.
    Matrix sum(sd::Mat(1, 2, {{0}}, {{2,2}}, {{0,0}, {0,0}}));
    Matrix image(sd::Mat(8, 2, {{}, {0}, {0}, {0}, {0}, {0}, {1}, {1}},
        {{3,3}, {3,3}, {1,3}, {3,1}, {1,1}, {4,4}, {1,2}, {2,3}}, {{0,0}, {0,0}}));
    sd::PruningImageColumns<Matrix> columns;
    columns.seed(sum);
    sd::PruningProfile profile;
    require(columns.append(image, sum, &profile) == 4, "K filter discarded incomparable/earlier generators");
    require(profile.k_image_columns == 8 && profile.k_zero_columns == 1 &&
            profile.k_duplicate_columns == 3 && profile.k_retained_columns == 4,
            "K image filtering counters do not partition the columns");
    require(columns.append(image, sum) == 0, "K filter did not retain its index across batches");
    const auto expected = gl::geometric_col_degrees(sum);
    require(expected == gl::vec<gl::r2degree>{{2,2}, {1,3}, {3,1}, {1,1}, {1,2}},
            "K filter changed physical degrees while appending");
}

void check_parallel_k() {
    const gl::vec<gl::r2degree> births{{0,0}, {1,1}, {2,2}};
    auto parent = std::make_shared<const sd::Module>(
        sd::Mat(3, 3, {{0}, {1}, {2}}, {{4,4}, {6,6}, {8,8}}, births));
    const auto eta = sd::Hom::canonical_shift(parent, {2,2});
    const auto shifted = eta.target()->presentation().row_degrees;
    const sd::Hom f(parent, eta.target(), sd::Mat(3, 3, {{1}, {}, {}}, births, shifted));
    const sd::Hom g(parent, eta.target(), sd::Mat(3, 3, {{}, {2}, {}}, births, shifted));
    const sd::Hom zero(parent, eta.target(), sd::Mat(3, 3, {{}, {}, {}}, births, shifted));
    std::vector<sd::Hom> maps;
    // Different halves contribute different images. Odd group sizes cross both
    // worker and 16-image batch boundaries, with redundant/zero maps mixed in.
    for (int j = 0; j < 97; ++j)
        maps.push_back(j % 11 == 0 ? zero : j % 7 == 0 ? eta : j < 48 ? f : g);
    const sd::Submodule expected(parent,
        sd::Mat(3, 3, {{0}, {1}, {2}}, {{2,2}, {2,2}, {2,2}}, births));
    for (bool filtered : {false, true}) for (bool adaptive : {false, true}) for (bool batched : {false, true})
        for (bool projected : {false, true}) {
            sd::PruningOptions options;
            options.k_filter = filtered;
            options.restrict_maps = adaptive;
            options.k_selection = "always"; // Compare identical work; auto depends on measured costs.
            options.k_batch = batched;
            options.proj_solve = projected;
            options.threads = 1;
            sd::PruningProfile serial_timing;
            const auto serial = sd::compute_pruning_k(eta, maps, &serial_timing, options, false);
            require(serial.first.equals(expected) && serial.second > 2,
                    "K fixture did not propagate images across passes");
            for (int threads : {1, 2, 4, 12}) {
                options.threads = threads;
                sd::PruningProfile timing;
                const auto parallel = sd::compute_pruning_k(eta, maps, &timing, options, false);
                require(parallel.first.equals(serial.first) && parallel.second == serial.second,
                        "Parallel image sums changed K or its pass count");
                require(timing.k_image.calls == serial_timing.k_image.calls &&
                        timing.k_preimage.calls == serial_timing.k_preimage.calls,
                        "Parallel K lost image/preimage timing calls");
                if (threads > 1)
                    require(timing.k_merge.calls > 0, "Parallel K did not merge different image sums");
            }
        }
}

void check_k_column_budget() {
    // One productive image crosses the 256-column budget; repeated maps then
    // exercise the index after minimization, rather than only a final flush.
    constexpr int width = 270, size = 2 * width;
    gl::array<int> relations(size), image(size);
    gl::vec<gl::r2degree> births(size, {0,0}), deaths;
    for (int j = 0; j < size; ++j) {
        relations[j] = {j};
        deaths.push_back(j < width ? gl::r2degree{1,1} : gl::r2degree{3,3});
        if (j < width) image[j] = {j + width};
    }
    auto parent = std::make_shared<const sd::Module>(sd::Mat(size, size, relations, deaths, births));
    const auto eta = sd::Hom::canonical_shift(parent, {2,2});
    const sd::Hom f(parent, eta.target(), sd::Mat(size, size, image, births,
        eta.target()->presentation().row_degrees));
    const std::vector<sd::Hom> maps(3, f);
    auto options = options_for(0);
    options.k_batch = true;
    const auto baseline = sd::compute_pruning_k(eta, maps, nullptr, options, false);
    options.k_filter = true;
    sd::PruningProfile profile;
    const auto filtered = sd::compute_pruning_k(eta, maps, &profile, options, false);
    require(filtered.first.equals(baseline.first) && filtered.second == baseline.second,
            "K retained-column budget changed the result or pass count");
    require(profile.k_retained_columns >= width && profile.k_reduce.calls > 0 &&
            profile.k_duplicate_columns >= width,
            "K fixture did not cross the column budget or reuse the minimized index");
}

void check_worker_budget_handoff() {
    const gl::vec<gl::r2degree> births{{0,0}, {1,1}, {2,2}};
    auto parent = std::make_shared<const sd::Module>(
        sd::Mat(3, 3, {{0}, {1}, {2}}, {{4,4}, {6,6}, {8,8}}, births));
    const auto eta = sd::Hom::canonical_shift(parent, {2,2});
    const auto shifted = eta.target()->presentation().row_degrees;
    const sd::Hom f(parent, eta.target(), sd::Mat(3, 3, {{1}, {}, {}}, births, shifted));
    const sd::Hom g(parent, eta.target(), sd::Mat(3, 3, {{}, {2}, {}}, births, shifted));
    std::vector<sd::Hom> maps;
    for (int j = 0; j < 97; ++j) maps.push_back(j < 48 ? f : g);
    for (bool compute_i : {false, true}) for (bool adaptive : {false, true}) {
        auto options = options_for(0);
        options.restrict_maps = adaptive;
        options.k_filter = true;
        const auto baseline = compute_i
            ? sd::compute_pruning_i(eta, maps, nullptr, options, false)
            : sd::compute_pruning_k(eta, maps, nullptr, options, false);
        std::atomic<int> budget{1};
        sd::PruningProfile profile;
        // Deterministically donate workers after pass one, in either direction.
        // Starting at one also exercises the serial-to-parallel transition.
        profile.trace_step = [&](auto field, bool completed, double) {
            if (completed && field == (compute_i ? &sd::PruningProfile::i_equal : &sd::PruningProfile::k_equal))
                budget.store(5, std::memory_order_relaxed);
        };
        const auto result = compute_i
            ? sd::compute_pruning_i(eta, maps, &profile, options, false, nullptr, false, &budget)
            : sd::compute_pruning_k(eta, maps, &profile, options, false, nullptr, false, &budget);
        require(result.first.equals(baseline.first) && result.second == baseline.second && result.second > 1,
                "Worker handoff changed I/K or the pass count");
        require((compute_i ? profile.i_thread_budget_max : profile.k_thread_budget_max) == 5,
                "The remaining phase did not consume its donated worker budget");
        if (!adaptive)
            require((compute_i ? profile.i_intersection.calls : profile.k_merge.calls) > 0,
                    "Worker handoff did not switch from serial work to parallel groups");
    }
}

void check_projected_preimages() {
    std::mt19937 random(42);
    for (int example = 0; example < 40; ++example) {
        const int rows = example % 6;
        gl::vec<gl::r2degree> row_degrees;
        for (int r = 0; r < rows; ++r)
            row_degrees.push_back({double(random() % 4), double(random() % 4)});
        auto make_matrix = [&](int count) {
            gl::vec<gl::r2degree> degrees;
            gl::array<int> columns(count);
            for (int c = 0; c < count; ++c) {
                degrees.push_back({double(random() % 5), double(random() % 5)});
                for (int r = 0; r < rows; ++r)
                    if (gl::Degree_traits<gl::r2degree>::smaller_equal(row_degrees[r], degrees.back()) && random() % 2)
                        columns[c].push_back(r);
            }
            return sd::Mat(count, rows, columns, degrees, row_degrees);
        };
        auto map = make_matrix(example % 7);
        auto presentation = make_matrix(example % 5);
        auto submodule = make_matrix(example % 4);
        auto domain = std::make_shared<const sd::Module>(
            sd::Mat(0, map.get_num_cols(), {}, {}, map.col_degrees));
        sd::Submodule expected(domain, map.inverse_image_copy(presentation, submodule));
        for (bool projected : {false, true}) for (bool dense : {false, true}) {
            sd::Submodule actual(domain, gl::inverse_image_generators(map, presentation, submodule, projected, dense));
            require(actual.equals(expected), "Projected/dense preimage differs from full kernel");
            require(actual.generator_map().generator_lift().row_degrees == map.col_degrees,
                    "Preimage changed its domain basis");
            auto combined = presentation;
            combined.append_matrix(submodule);
            auto reduced = sd::pruning_reduce_target(std::move(combined));
            require(reduced.row_degrees == map.row_degrees, "Target preparation changed the ambient basis");
            sd::Submodule reused(domain, sd::pruning_preimage_with_target(map, reduced, projected));
            require(reused.equals(expected), "Reused target changed the preimage");
        }
    }
}

void check_adaptive_restriction_grades() {
    auto parent = std::make_shared<const sd::Module>(sd::Mat(0, 1, {}, {}, {{0, 0}}));
    sd::Mat identity(1, 1, {{0}}, {{0, 0}}, {{0, 0}});
    std::vector<sd::Hom> maps{sd::Hom(parent, parent, identity), sd::Hom(parent, parent, identity)};
    sd::Mat target(1, 1, {{0}}, {{1, 1}}, {{0, 0}});
    sd::Mat later(1, 1, {{0}}, {{2, 2}}, {{0, 0}});
    for (int threads : {1, 2, 3, 4}) {
        require(sd::pruning_adaptive_restriction(maps, identity, target, threads) == std::vector<std::size_t>{0},
                "A later target generator incorrectly killed an earlier map restriction");
        require(sd::pruning_adaptive_restriction(maps, later, target, threads).empty(),
                "A target generator did not kill a restriction at a later grade");
    }
    for (std::size_t failing_job : {0u, 1u}) {
        bool caught = false;
        try {
            gl::parallel_for(4, 2, [&](std::size_t i) {
                if (i == failing_job) throw std::runtime_error("worker failure");
            });
        } catch (const std::runtime_error& error) {
            caught = std::string(error.what()) == "worker failure";
        }
        require(caught, "Parallel worker exception was lost");
    }
}

void check_large_dataset_normal_forms() {
    // More than 32 distinct grades exercises bounded-cache eviction and concurrent readers.
    gl::vec<gl::r2degree> degrees;
    for (int i = 0; i < 64; ++i) degrees.push_back({double(i % 8), double(i / 8)});
    sd::Mat source(0, 64, {}, {}, degrees);
    sd::Mat target(4, 3, {{0}, {1}, {0,1,2}, {0}},
                   {{2,1}, {1,2}, {4,4}, {5,5}}, {{0,0}, {0,0}, {0,0}});
    const auto reducers = gl::prepare_target_relation_reducers(target, degrees);
    std::vector<sd::Mat> maps;
    std::vector<gl::vec<std::ptrdiff_t>> expected;
    gl::CompositionCoefficientBasis span;
    std::vector<std::size_t> indices;
    std::mt19937 random(9342);
    for (int m = 0; m < 65; ++m) {
        gl::array<int> columns(64);
        for (auto& column : columns)
            for (int r = 0; r < 3; ++r) if (random() % 3 == 0) column.push_back(r);
        maps.emplace_back(64, 3, columns, degrees, target.row_degrees);
        auto normal = maps.back();
        gl::normalize_map_modulo_target_relations(normal, reducers);
        gl::vec<std::ptrdiff_t> entries;
        for (int c = 0; c < 64; ++c)
            for (auto r : normal.column(c)) entries.push_back(c * 3 + r);
        expected.push_back(entries);
        if (span.insert({entries.begin(), entries.end()})) indices.push_back(m);
    }
    for (int threads : {1, 4}) {
        const gl::MapCoefficientContext<sd::Mat> context(source, target, threads);
        gl::parallel_for(maps.size(), threads, [&](std::size_t m) {
            gl::vec<std::ptrdiff_t> entries;
            for (int c = 0; c < 64; ++c)
                for (auto r : maps[m].column(c)) entries.push_back(c * 3 + r);
            require(context.normal(entries) == expected[m], "Bounded relation cache changed a normal form");
        });
        const auto actual = gl::independent_matrix_family_indices_modulo_target_relations<sd::Mat>(
            maps.size(), [&](std::size_t m) { return maps[m]; }, target, degrees, threads);
        require(actual == indices, "Streaming batches changed the selected basis indices");
    }
}

void check_coefficient_families_and_batches() {
    // Duplicates and F2 cancellations straddle several 32-map batch boundaries.
    auto parent = std::make_shared<const sd::Module>(sd::Mat(0, 3, {}, {}, {{0,0}, {1,0}, {0,1}}));
    const auto eta = sd::Hom::canonical_shift(parent, {3,3});
    sd::PruningCoefficients coefficients(97, 9);
    coefficients.resize_data(97);
    std::mt19937 random(572934);
    for (int c = 0; c < 97; ++c) {
        gl::vec<std::ptrdiff_t> entries;
        if (c % 3) for (int r = 0; r < 9; ++r) if (random() % 2) entries.push_back(r);
        coefficients.set_col(c, entries);
    }
    const auto maps = gl::homomorphisms_from_coefficients(coefficients, eta.domain(), eta.target());
    const sd::PruningMapFamily<sd::Mat> family(coefficients, eta.domain(), eta.target());
    const auto source = parent->whole_submodule().generator_map().generator_lift();
    sd::Mat target(2, 3, {{0,1}, {1,2}}, {{1,0}, {0,1}}, eta.target()->presentation().row_degrees);
    std::vector<sd::Mat> restrictions;
    for (std::size_t i = 0; i < maps.size(); ++i) {
        const auto lift = family[i].generator_lift();
        require(sd::pruning_same_generators(lift, maps[i].generator_lift()), "Coefficient family changed a lift");
        require(lift.row_degrees == maps[i].generator_lift().row_degrees, "Coefficient family changed target grades");
        restrictions.push_back(maps[i].generator_lift() * source);
    }
    auto reference = gl::matrix_family_coefficients_modulo_target_relations(restrictions, target);
    reference.column_reduction_triangular();
    std::vector<std::size_t> expected;
    for (std::ptrdiff_t i = 0; i < reference.get_num_cols(); ++i)
        if (!reference.is_zero(i)) expected.push_back(i);
    for (int threads : {1, 2, 4}) {
        require(sd::pruning_adaptive_restriction(family, source, target, threads) == expected,
                "Batched coefficient restrictions changed the independent indices");
        require(sd::pruning_adaptive_restriction(maps, source, target, threads) == expected,
                "Batched materialized restrictions changed the independent indices");
    }
    using Grid = gl::GridGradedSparseMatrix<double, 2, int>;
    auto grid_parent = std::make_shared<const gl::Module<Grid>>(Grid(parent->presentation()));
    const auto grid_eta = gl::Homomorphism<Grid>::canonical_shift(grid_parent, {3,3});
    const sd::PruningMapFamily<Grid> grid_family(coefficients, grid_eta.domain(), grid_eta.target());
    const auto grid_source = grid_parent->whole_submodule().generator_map().generator_lift();
    require(sd::pruning_adaptive_restriction(grid_family, grid_source, Grid(target), 2) == expected,
            "Batched restrictions changed physical grid degrees");
    auto later = source;
    later.col_degrees[0] = {0.5,0.5};
    require(!sd::pruning_same_generators(source, later), "Cache equality ignored generator degrees");
}

template<std::size_t Dimension>
void check_other_dimensions() {
    using Matrix = gl::GridGradedSparseMatrix<double, Dimension, int>;
    using Module = gl::Module<Matrix>;
    typename Matrix::GridD early{}, late{};
    early.fill(0.25); late.fill(1.25);
    auto parent = std::make_shared<const Module>(Matrix(0, 2, {}, {early, late}));
    sd::PruningProfile expected_profile;
    const auto expected = sd::pruning_pair(*parent, 0.5, false, &expected_profile);
    for (unsigned added = 0; added < 64; ++added) for (unsigned prior : {0u, 3u}) {
        sd::PruningProfile profile;
        const auto options = options_for(prior | (added << 2));
        const auto result = sd::pruning_pair(*parent, 0.5, false, &profile, options);
        require(result.first.equals(expected.first) && result.second.equals(expected.second),
                "New switches changed pruning in another coordinate dimension");
        if (options.thm32)
            require(profile.i_iterations == expected_profile.i_iterations && profile.k_iterations == expected_profile.k_iterations,
                    "New switches changed iteration counts in another coordinate dimension");
    }
}

void check_composition_generators() {
    // Use a small artificial conversion limit to exercise the uncapped path.
    sd::Mat free(0, 2, {}, {}, {{0, 0}, {0, 0}});
    free.compute_rows_forward();
    require(gl::hom_space_basis_new(free, free, true, false, true, 1).empty(),
            "Explicit Hom-space conversion limit was ignored");
    require(gl::hom_space_basis_new(free, free, true, false, true, 0).size() == 4,
            "Uncapped Hom-space basis lost endomorphisms");
    auto free_parent = std::make_shared<const sd::Module>(free);
    for (bool full : {false, true}) for (bool composition : {false, true}) {
        sd::PruningOptions options;
        options.thm32 = !(full);
        options.composition_generators = composition;
        sd::PruningProfile profile;
        auto [eta, i_maps, k_maps] = sd::prepare_pruning_pair(*free_parent, 0, &profile, options);
        require(profile.original_maps == (full ? 4 : 0),
                "Full-End control did not bypass the quotient");
        if (!composition) {
            require(profile.end0.calls == 0 && profile.composition.calls == 0,
                    "Disabled composition still computed End_0 or composition generators");
            require(profile.hom_quotient.calls == 1 && profile.hom_dimension ==
                    profile.original_maps + profile.shift_image_dimension,
                    "Disabled composition lost Hom/quotient profiling");
        }
        if (full && !composition)
            require(i_maps.size() == 4, "Full-End control did not retain the complete map basis");
    }
    // Exercise quotient coordinates beyond a machine word: 10 incomparable
    // free generators give dim Hom=100, dim End=10, hence dim Q=90.
    gl::vec<gl::r2degree> degrees;
    for (int j = 0; j < 10; ++j) degrees.push_back({double(j), double(9-j)});
    auto parent = std::make_shared<const sd::Module>(sd::Mat(0, 10, {}, {}, degrees));
    const auto eta = sd::Hom::canonical_shift(parent, {10, 10});
    sd::PruningProfile profile;
    const std::pair<std::vector<gl::Homomorphism<sd::Mat>>, std::vector<gl::Homomorphism<sd::Mat>>>
        families = sd::pruning_composition_generators(
            eta, gl::r2degree{10, 10}, gl::HomAlgorithm::hom_exactness, &profile);
    require(profile.original_maps == 90 && profile.quotient_dimension == 90,
            "Incorrect large Hom quotient dimension");
    require(profile.end_dimension == 10 && profile.i_maps == families.first.size() &&
            profile.k_maps == families.second.size(), "Composition statistics differ from map families");
    require(!families.first.empty() && families.first.size() < 90 &&
            !families.second.empty() && families.second.size() < 90,
            "Composition search did not reduce the nontrivial map families");

    std::mt19937 random(20261103);
    for (int example = 0; example < 12; ++example) {
        gl::vec<gl::r2degree> rows, columns;
        gl::array<int> relations(3);
        for (int r = 0; r < 3; ++r)
            rows.push_back({double(random() % 3), double(random() % 3)});
        for (int c = 0; c < 3; ++c) {
            columns.push_back({double(random() % 4), double(random() % 4)});
            for (int r = 0; r < 3; ++r)
                if (gl::Degree_traits<gl::r2degree>::smaller_equal(rows[r], columns[c]) && random() % 2)
                    relations[c].push_back(r);
        }
        check_pruning(sd::Mat(3, 3, relations, columns, rows), double(example % 4) / 4);
    }
}

void require_composition_span(const std::vector<sd::Hom>& basis, const std::vector<sd::Hom>& end,
                              const std::vector<sd::Hom>& maps, const gl::r2degree& delta,
                              const std::vector<sd::Hom>& denominator, bool left) {
    if (basis.empty()) { require(maps.empty(), "Empty quotient gained generators"); return; }
    const auto actions = gl::endomorphism_composition_action(basis, end, delta, left, denominator);
    const auto coordinates = gl::homomorphism_quotient_coordinates(basis, maps, denominator);
    gl::SparseMatrix<std::ptrdiff_t> generated(0, basis.size());
    for (const auto& action : actions) {
        const auto product = action * coordinates;
        for (std::ptrdiff_t c = 0; c < product.get_num_cols(); ++c)
            generated.append_col(product.get_col(c));
    }
    generated.compute_num_cols();
    generated.column_reduction_triangular(true);
    require(std::size_t(generated.get_num_cols()) == basis.size(),
            "Generators failed an independent complete-action spanning check");
}

// Independently build the complete action only on tiny fixtures, then check
// that every budgeted output generates ALL quotient coordinates on both sides.
void check_budgeted_composition_certificates() {
    const std::vector<sd::Mat> examples{
        sd::Mat(0, 3, {}, {}, {{0,0}, {1,1}, {2,2}}),
        sd::Mat(0, 4, {}, {}, {{0,1}, {0,1}, {1,0}, {1,0}}),
        sd::Mat(2, 3, {{0,1}, {1,2}}, {{2,2}, {3,3}}, {{0,0}, {1,1}, {2,2}}),
        // Nonminimal cover: a same-birth relation changes possible lifts.
        sd::Mat(1, 3, {{0,1}}, {{0,0}}, {{0,0}, {0,0}, {1,1}}),
        // No generator ever vanishes and every generator occurs in a relation:
        // the inexpensive ungraded check must reject all elementary factors.
        sd::Mat(2, 3, {{0,1}, {1,2}}, {{3,3}, {4,4}}, {{0,0}, {1,1}, {2,2}})
    };
    for (std::size_t example = 0; example < examples.size(); ++example) {
        auto parent = std::make_shared<const sd::Module>(examples[example]);
        const gl::r2degree delta{3,3};
        const auto eta = sd::Hom::canonical_shift(parent, delta);
        const auto end = gl::module_endomorphism_basis(parent, gl::HomAlgorithm::hom_exactness);
        const auto hom = gl::module_hom_space_basis(parent, eta.target(), gl::HomAlgorithm::hom_exactness);
        for (bool quotient : {false, true}) {
            std::vector<sd::Hom> denominator;
            if (quotient) for (const auto& e : end) denominator.push_back(e.compose(eta));
            const auto basis = gl::homomorphism_quotient_basis(hom, denominator);
            // Check the production quotient representatives against the
            // independently computed full Hom space and canonical-shift image.
            for (auto algorithm : {gl::HomAlgorithm::optimised, gl::HomAlgorithm::full_restriction,
                                   gl::HomAlgorithm::hom_exactness}) for (bool single : {false, true}) {
                const auto families = sd::pruning_composition_generators(
                    eta, delta, algorithm, nullptr, !quotient, {}, single);
                require_composition_span(basis, end, families.first, delta, denominator, true);
                require_composition_span(basis, end, families.second, delta, denominator, false);
            }
            for (int setting = 0; setting < 5; ++setting) {
                gl::CompositionGeneratorOptions options;
                options.nilpotent_sample = true;
                options.nilpotent_sample_rounds = 8; // Exercise lowering, which is now opt-in.
                options.e0_broad_orbit = false;
                if (setting == 1) options.nilpotent_visits = options.max_pair_visits = 0;
                if (setting == 2) { options.nilpotent_visits = 3; options.max_pair_visits = 5; }
                if (setting == 3) options.e0_orbit_trials = 0;
                if (setting == 4) options.max_product_terms = 0;
                std::array<gl::CompositionGeneratorStats, 2> stats;
                const auto result = gl::budgeted_composition_generators(basis, end, denominator, options, &stats);
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto& maps = side ? result.second : result.first;
                    require(maps.size() <= basis.size(), "Budgeted search increased the family size");
                    require(stats[side].products <= stats[side].pair_visits &&
                            stats[side].pair_visits <= options.max_pair_visits, "Composition budget exceeded");
                    require(stats[side].certificate_visits <= options.nilpotent_visits,
                            "Elementary certificate budget exceeded");
                    if (setting == 1) require(maps.size() == basis.size(), "Zero budget lost basis vectors");
                    if (setting == 4) require(maps.size() == basis.size(), "Rejected products removed basis vectors");
                    for (std::size_t j = 0; j < stats[side].seeds; ++j) {
                        std::size_t entries = 0;
                        for (int c = 0; c < maps[j].generator_lift().get_num_cols(); ++c)
                            entries += maps[j].generator_lift().column(c).size();
                        require(entries <= options.e0_orbit_seed_terms, "Retained candidate exceeded the density cap");
                    }
                    if (example == 1 && quotient && setting == 0)
                        require(maps.size() == 1, "Disjoint-support candidates missed the two identity cross blocks");
                    if (example == 1 && setting != 1)
                        require(stats[side].nilpotent_endomorphisms == 0,
                                "Equal-degree off-diagonal entries were mistaken for lowering maps");
                    if (example == 0 && setting == 3 && quotient)
                        require(stats[side].nilpotent_rank > 0 && maps.size() < basis.size(),
                                "Nilpotent actions failed to remove generators without retained seeds");
                    if (example == 4)
                        require(stats[side].certificate_visits == 0 && stats[side].elementary_certificates == 0,
                                "Impossible elementary factors were searched");
                    require_composition_span(basis, end, maps, delta, denominator, side == 0);
                }
            }
            // Structured action works even when the nilpotent group is disabled.
            if (example == 0 && quotient) for (unsigned stages = 0; stages < 8; ++stages) {
                gl::CompositionGeneratorOptions options;
                options.nilpotent_reduction = stages & 3;
                options.nilpotent = stages & 1;
                options.nilpotent_sample = stages & 2;
                options.e0_orbit = stages & 4;
                options.nilpotent_sample_rounds = 8;
                std::array<gl::CompositionGeneratorStats, 2> stats;
                const auto result = gl::budgeted_composition_generators(basis, end, denominator, options, &stats);
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto& maps = side ? result.second : result.first;
                    require_composition_span(basis, end, maps, delta, denominator, side == 0);
                    if (!(stages & 1)) require(stats[side].certificate_visits == 0,
                                              "Disabled direct certificates were visited");
                    if (!(stages & 2)) require(stats[side].nilpotent_endomorphisms == 0,
                                              "Disabled lowering search built its action index");
                    if (!(stages & 4)) require(stats[side].seeds == 0,
                                              "Disabled structured seeds were retained");
                    if (stages == 4 && !basis.empty())
                        require(stats[side].structured_attempts > 0 && stats[side].nilpotent_rank == 0,
                                "Structured action depended on the nilpotent group");
                    require(stats[side].orbit_attempts == 0, "Default broad action search ran");
                    if (!stages) require(maps.size() == basis.size() && stats[side].coordinate_preparations == 0,
                                         "All-disabled stages prepared coordinates or changed the family");
                }
            }
            // Independent switches, partial orbits, and chaining the original
            // coordinate certificate (the nilpotent-reduction output need not be a VS basis).
            const auto prepared = basis.empty() ? nullptr :
                std::make_unique<gl::PreparedCompositionCoordinates<sd::Mat>>(basis, denominator);
            for (unsigned method = 0; method < 4; ++method) for (int budget = 0; budget < 11; ++budget) {
                gl::CompositionGeneratorOptions options;
                options.nilpotent_sample = true;
                options.nilpotent_sample_rounds = 8;
                options.orbit_rounds = 12;
                options.nilpotent_reduction = method & 1;
                options.e0_orbit = method & 1;
                options.e0_broad_orbit = method & 2;
                if (budget == 1) options.orbit_max_pair_visits = 1;
                if (budget == 2) options.orbit_max_seed_terms = 0;
                if (budget == 3) options.orbit_max_product_terms = 0;
                if (budget == 4) { options.orbit_rounds = 6; options.orbit_seed_mode = "sum"; }
                if (budget == 5) { options.orbit_rounds = 12; options.orbit_seed_mode = "random"; options.orbit_random_seed = 42; }
                if (budget == 6) options.orbit_rounds = 0;
                if (budget == 7) { options.orbit_min_gain = basis.size() + 1; options.orbit_patience = 2; }
                if (budget == 8) { options.orbit_max_product_terms = 0; options.orbit_patience = 0; options.orbit_rounds = 5; }
                if (budget == 9) {
                    options.orbit_scale = true;
                    options = gl::scaled_composition_orbit_options(options, basis.size(), end.size());
                }
                if (budget == 10) { options.orbit_max_seed_basis = 2; options.orbit_max_seed_terms = 4; }
                std::array<gl::CompositionGeneratorStats, 2> stats;
                const auto result = gl::budgeted_composition_generators(
                    basis, end, denominator, options, &stats, prepared.get());
                if (budget == 0 || budget == 1 || budget == 5 || budget == 10) for (int threads : {2, 3, 6}) {
                    std::array<gl::CompositionGeneratorStats, 2> threaded_stats;
                    const auto threaded = gl::budgeted_composition_generators(
                        basis, end, denominator, options, &threaded_stats, threads == 2 ? prepared.get() : nullptr, threads);
                    require(threaded_stats[0].coordinate_preparations + threaded_stats[1].coordinate_preparations <= 1,
                            "Parallel composition prepared shared coordinates more than once");
                    for (std::size_t side = 0; side < 2; ++side) {
                        const auto& a = side ? result.second : result.first;
                        const auto& b = side ? threaded.second : threaded.first;
                        require(a.size() == b.size(), "Parallel composition changed the generator count");
                        for (std::size_t j = 0; j < a.size(); ++j)
                            require(a[j].generator_lift().data == b[j].generator_lift().data,
                                    "Parallel composition changed an ordered generator");
                        require(threaded_stats[side].products <= threaded_stats[side].pair_visits &&
                                threaded_stats[side].pair_visits <= options.max_pair_visits,
                                "Parallel product batch exceeded the nilpotent budget");
                        const auto orbit_limit = options.orbit_max_pair_visits ? options.orbit_max_pair_visits : options.orbit_rounds * end.size();
                        require(threaded_stats[side].orbit_pair_visits <= orbit_limit,
                                "Parallel product batch exceeded the orbit budget");
                        require_composition_span(basis, end, b, delta, denominator, side == 0);
                    }
                }
                if (budget == 5) {
                    const auto repeat = gl::budgeted_composition_generators(basis, end, denominator, options, nullptr, prepared.get());
                    for (std::size_t side = 0; side < 2; ++side) {
                        const auto& a = side ? result.second : result.first;
                        const auto& b = side ? repeat.second : repeat.first;
                        require(a.size() == b.size(), "Fixed random seed changed the generator count");
                        for (std::size_t j = 0; j < a.size(); ++j)
                            for (int c = 0; c < a[j].generator_lift().get_num_cols(); ++c)
                                require(a[j].generator_lift().get_col(c) == b[j].generator_lift().get_col(c),
                                        "Fixed random seed changed a generator");
                    }
                }
                for (std::size_t side = 0; side < 2; ++side) {
                    const auto& maps = side ? result.second : result.first;
                    require(maps.size() <= basis.size(), "Compression increased the family size");
                    const auto visit_limit = options.orbit_max_pair_visits ? options.orbit_max_pair_visits : options.orbit_rounds * end.size();
                    require(stats[side].orbit_pair_visits <= visit_limit, "Complement-orbit exceeded its visit budget");
                    require(stats[side].orbit_attempts <= options.orbit_rounds, "Orbit round limit exceeded");
                    if (budget == 7) require(stats[side].orbit_attempts <= 2, "Low-gain patience did not stop the search");
                    if (budget == 8)
                        require(stats[side].orbit_attempts == 0,
                                "Zero product budget did not disable Orbit");
                    require(stats[side].largest_orbit_seed <= options.orbit_max_seed_terms,
                            "Complement-orbit exceeded its density budget");
                    if (method && !basis.empty()) {
                        require(stats[side].certificate_generators >= stats[side].lowering_generators &&
                                stats[side].lowering_generators >= stats[side].nilpotent_generators &&
                                stats[side].nilpotent_generators >= stats[side].structured_generators,
                                "Composition stage counts are not monotone");
                        for (double seconds : {stats[side].shared_setup_seconds, stats[side].setup_seconds,
                                stats[side].certificate_seconds, stats[side].lowering_seconds,
                                stats[side].seed_seconds, stats[side].orbit_seconds,
                                stats[side].output_seconds, stats[side].coordinate_seconds})
                            require(seconds >= 0, "Composition stage timing is negative");
                        require(maps.size() <= stats[side].structured_generators,
                                "Adding the orbit stage increased the nilpotent-reduction output");
                        if (budget == 2 || budget == 3 || budget == 6 || budget == 8) require(maps.size() == stats[side].structured_generators,
                                                "Skipped orbits changed the generating family");
                    }
                    if (method == 0) require(maps.size() == basis.size(), "Disabled methods lost basis maps");
                    require_composition_span(basis, end, maps, delta, denominator, side == 0);
                }
            }

        }
    }
}

void check_elementary_composition_certificates() {
    const std::vector<gl::r2degree> births{{0,2}, {1,3}, {3,0}};
    const gl::r2degree delta{3,3};
    const std::vector<sd::Mat> examples{
        sd::Mat(0, 3, {}, {}, births),
        // E_01 violates the relation g_0 + g_1, although the row match exists.
        sd::Mat(1, 3, {{0,1}}, {{4,4}}, births),
        // E_01 is valid, but moving E_02 to row 1 violates the death of g_2.
        sd::Mat(3, 3, {{2}, {0}, {1}}, {{4,0}, {7,3}, {8,4}}, births)
    };
    for (std::size_t example = 0; example < examples.size(); ++example) {
        auto parent = std::make_shared<const sd::Module>(examples[example]);
        const auto eta = sd::Hom::canonical_shift(parent, delta);
        auto end = gl::module_endomorphism_basis(parent, gl::HomAlgorithm::hom_exactness);
        const auto hom = gl::module_hom_space_basis(parent, eta.target(), gl::HomAlgorithm::hom_exactness);
        std::vector<sd::Hom> denominator;
        for (const auto& e : end) denominator.push_back(e.compose(eta));
        const auto basis = gl::homomorphism_quotient_basis(hom, denominator);
        const auto target_births = gl::geometric_row_degrees(eta.target()->presentation());
        const sd::Mat t(3, 3, {{}, {0}, {}}, births, births);
        const sd::Mat h(3, 3, {{}, {}, {1}}, births, target_births);
        const sd::Mat f(3, 3, {{}, {}, {0}}, births, target_births);
        require(gl::is_homomorphism(examples[example], eta.target()->presentation(), f),
                "Elementary certificate fixture has an invalid F");
        require(gl::is_homomorphism(examples[example], examples[example], t) == (example != 1),
                "Elementary certificate fixture has the wrong T compatibility");
        require(gl::is_homomorphism(examples[example], eta.target()->presentation(), h) == (example != 2),
                "Elementary certificate fixture has the wrong H compatibility");
        if (example == 0) {
            // These one-dimensional Hom subspaces are invariant, but their
            // row/column-moved factors lie outside the supplied subspace.
            gl::CompositionGeneratorOptions isolated;
            isolated.e0_broad_orbit = false;
            isolated.nilpotent_sample_rounds = isolated.e0_orbit_trials = 0;
            const sd::Mat right_f(3, 3, {{}, {2}, {}}, births, target_births);
            for (const auto& lift : {f, right_f}) {
                const std::vector<sd::Hom> subspace{sd::Hom(parent, eta.target(), lift)};
                std::array<gl::CompositionGeneratorStats, 2> stats;
                const auto result = gl::budgeted_composition_generators(subspace, end, {}, isolated, &stats);
                require(result.first.size() == 1 && result.second.size() == 1 &&
                        stats[0].elementary_certificates == 0 && stats[1].elementary_certificates == 0,
                        "A factor outside the supplied Hom subspace removed a generator");
            }
            // Hide E_01 in a basis combination. The new pass must validate this
            // factor on demand instead of relying on a lowering End basis vector.
            for (auto& e : end) {
                auto& lift = e.generator_lift();
                if (lift.column(0).empty() && lift.get_col(1) == gl::vec<int>{0} && lift.column(2).empty())
                    lift.set_col(0, {0});
            }
        }
        for (std::size_t visits : {std::size_t(0), std::size_t(1), std::size_t(8192)}) {
            gl::CompositionGeneratorOptions options;
            options.e0_broad_orbit = false;
            options.nilpotent_sample_rounds = options.e0_orbit_trials = 0;
            options.nilpotent_visits = visits;
            std::array<gl::CompositionGeneratorStats, 2> stats;
            const auto result = gl::budgeted_composition_generators(basis, end, denominator, options, &stats);
            for (std::size_t side = 0; side < 2; ++side) {
                const auto& maps = side ? result.second : result.first;
                require(stats[side].products == 0 && stats[side].certificate_visits <= visits,
                        "Direct certificate performed a product or exceeded its visit cap");
                if (!visits) require(maps.size() == basis.size(), "Disabled certificates removed maps");
                if (example == 0 && visits == 8192)
                    require(stats[side].nilpotent_endomorphisms == 0 &&
                            stats[side].elementary_certificates > 0 && maps.size() < basis.size(),
                            "Direct certificate missed a factor hidden in End basis combinations");
                if (example == 1 || (example == 2 && side == 0))
                    require(stats[side].elementary_certificates == 0,
                            "Invalid elementary factor passed the relation checks");
                require_composition_span(basis, end, maps, delta, denominator, side == 0);
            }
        }
        if (example == 0) {
            gl::CompositionGeneratorOptions options;
            options.e0_broad_orbit = false;
            options.nilpotent_visits = 1;
            options.max_pair_visits = 0; // Certificates do not consume action-pair visits.
            options.e0_orbit = false; // Explicitly request a certificate-only run.
            std::array<gl::CompositionGeneratorStats, 2> stats;
            const auto result = gl::budgeted_composition_generators(basis, end, denominator, options, &stats);
            for (std::size_t side = 0; side < 2; ++side) {
                require(stats[side].certificate_visits == 1 && stats[side].elementary_certificates <= 1 && stats[side].products == 0 &&
                        stats[side].coordinate_preparations == 0 && stats[side].seeds == 0,
                        "Certificate visit cap prepared coordinates or ordinary seeds");
                require_composition_span(basis, end, side ? result.second : result.first,
                                         delta, denominator, side == 0);
            }
            options.e0_orbit = true;
            options.max_pair_visits = 4;
            const auto with_actions = gl::budgeted_composition_generators(basis, end, denominator, options, &stats);
            for (std::size_t side = 0; side < 2; ++side) {
                require(stats[side].certificate_visits == 1 && stats[side].structured_attempts > 0,
                        "A filled certificate allowance silently disabled structured action");
                require_composition_span(basis, end, side ? with_actions.second : with_actions.first,
                                         delta, denominator, side == 0);
            }
        }
    }
}

void check_empty_hom_quotient() {
    // The first example had a nonempty lift quotient; the second did not.
    // Both have Q=0 and a zero shift map, hence I=M and K=M.
    for (const auto& matrix : {
            sd::Mat(2, 2, {{0}, {1}}, {{0.5,0}, {1.5,0}}, {{0,0}, {1,0}}),
            sd::Mat(1, 1, {{0}}, {{0.5,0}}, {{0,0}})}) {
        auto parent = std::make_shared<const sd::Module>(matrix);
        const auto eta = sd::Hom::canonical_shift(parent, {2,2});
        require(gl::End_d_0(eta).empty(), "Zero Hom quotient retained a lift");
        for (unsigned mask : {0u, 4u, 8u, 16u, 32u, 63u}) {
            const auto pair = sd::pruning_pair(*parent, 1.0, false, nullptr, options_for(mask));
            require(pair.first.equals(parent->whole_submodule()), "Empty quotient changed I");
            require(pair.second.equals(parent->whole_submodule()), "Empty quotient lost the shift kernel");
        }
        for (bool quick : {false, true}) {
            auto copy = matrix;
            const auto pair = sd::pruning_pair(copy, 1.0, quick);
            require(sd::Submodule(parent, pair.second).equals(parent->whole_submodule()),
                    "Matrix pruning lost the empty-quotient shift kernel");
            copy = matrix;
            sd::PruningProfile profile;
            const auto result = sd::pruning_profiled(copy, 1.0, quick, &profile);
            require(sd::Module(result).dimension_at({1,1}) == 0,
                    "Profiled pruning lost the empty-quotient shift kernel");
        }
    }
}

void check_four_composition_controls() {
    // An antichain of births has only diagonal degree-zero endomorphisms.
    // One 65-entry sum must replace all 65 maps, exceeding the removed width cap.
    constexpr int count = 65;
    std::vector<gl::r2degree> births;
    for (int j = 0; j < count; ++j) births.push_back({double(j), double(count - j)});
    auto parent = std::make_shared<const sd::Module>(sd::Mat(0, count, {}, {}, births));
    std::vector<sd::Hom> basis;
    for (int j = 0; j < count; ++j) {
        sd::Mat lift(count, count, gl::array<sd::index_t>(count), births, births);
        lift.set_col(j, {j});
        basis.emplace_back(parent, parent, std::move(lift));
    }
    for (int setting = 0; setting < 6; ++setting) {
        gl::CompositionGeneratorOptions options;
        options.nilpotent_reduction = false;
        options.budget_scale = false;
        options.e0_orbit_trials = 1;
        options.e0_orbit_seed_terms = count;
        options.max_pair_visits = count;
        options.max_product_terms = 1;
        if (setting == 1) options.e0_orbit_trials = 0;
        if (setting == 2) options.e0_orbit_seed_terms = count - 1;
        if (setting == 3) options.max_pair_visits = 1;
        if (setting == 4) options.max_product_terms = 0;
        if (setting == 5) options.max_pair_visits = 0;
        std::array<gl::CompositionGeneratorStats, 2> stats;
        const auto result = gl::budgeted_composition_generators(basis, basis, {}, options, &stats);
        for (std::size_t side = 0; side < 2; ++side) {
            const auto& maps = side ? result.second : result.first;
            require(stats[side].structured_attempts <= options.e0_orbit_trials &&
                    stats[side].pair_visits <= options.max_pair_visits &&
                    stats[side].products <= stats[side].pair_visits,
                    "Four-control search exceeded a trial or pair allowance");
            const std::size_t expected = setting == 0 ? 1 : setting == 2 ? 2 : setting == 3 ? count - 1 : count;
            require(maps.size() == expected, "Four-control search ignored a cap or retained a width limit");
            for (std::size_t j = 0; j < stats[side].seeds; ++j) {
                std::size_t entries = 0;
                for (int c = 0; c < count; ++c) entries += maps[j].generator_lift().column(c).size();
                require(entries <= options.e0_orbit_seed_terms, "Four-control search exceeded the input-entry cap");
            }
            require_composition_span(basis, basis, maps, {0,0}, {}, side == 0);
        }
    }
}

void check_default_composition_scaling() {
    const gl::CompositionGeneratorOptions defaults;
    require(defaults.budget_scale && defaults.nilpotent_sample_rounds == 0 &&
            defaults.orbit_rounds == 0, "Default search profile changed");
    for (std::size_t q : {std::size_t(0), std::size_t(17240)}) {
        const auto small = gl::scaled_composition_seed_options(defaults, q);
        require(small.max_pair_visits == 524288 && small.e0_orbit_trials == 128 && small.e0_orbit_seed_terms == 256 &&
                small.max_product_terms == 65536 && small.nilpotent_visits == 262144,
                "640-point calibration or small-input floor changed");
    }
    const auto large = gl::scaled_composition_seed_options(defaults, 93334);
    require(large.max_pair_visits == 2838394 && large.e0_orbit_trials == 298 && large.e0_orbit_seed_terms == 596 &&
            large.max_product_terms == 65536 && large.nilpotent_visits == 262144,
            "Dimension scaling changed the four-control profile");
    require(gl::scaled_composition_seed_options(large, 93334).max_pair_visits == large.max_pair_visits,
            "Resolved counts were scaled twice");
    auto fixed = defaults;
    fixed.budget_scale = false;
    fixed.max_pair_visits = 7;
    fixed.e0_orbit_trials = 0;
    const auto unchanged = gl::scaled_composition_seed_options(fixed, 93334);
    require(unchanged.max_pair_visits == 7 && unchanged.e0_orbit_trials == 0,
            "Manual search limits were changed");
    fixed.budget_scale = true;
    fixed.max_pair_visits = std::numeric_limits<std::size_t>::max();
    const auto saturated = gl::scaled_composition_seed_options(fixed, fixed.max_pair_visits);
    require(saturated.max_pair_visits == fixed.max_pair_visits && saturated.e0_orbit_trials == 0,
            "Scaling overflowed or enabled a disabled seed stage");
}

int main(int argc, char** argv) {
    try {
        check_large_dataset_normal_forms();
        check_default_composition_scaling();
        check_four_composition_controls();
        check_parallel_preparation();
        {
            auto input = std::make_shared<const sd::Module>(std::string(PRUNING_TEST_PRESENTATIONS_DIR) + "/small_pres_with_nonzero_k_min_pres.firep");
            sd::PruningOptions options;
            options.k_selection = "always";
            const auto expected = sd::pruning_pair(*input, 0.5, false, nullptr, options);
            for (const std::string mode : {"auto", "always", "never", "disabled"}) {
                options.k_selection = mode == "disabled" ? "never" : mode;
                options.restrict_maps = mode != "disabled";
                options.threads = 4;
                sd::PruningProfile profile;
                std::array<std::size_t, 2> candidates{}, retained{}, maximum{};
                std::array<int, 2> passes{};
                profile.trace_restriction = [&](const char* phase, int, std::size_t count, std::size_t kept, double) {
                    const auto side = phase[0] == 'I' ? 0 : 1;
                    candidates[side] += count;
                    retained[side] += kept;
                    maximum[side] = std::max(maximum[side], kept);
                    ++passes[side];
                };
                const auto actual = sd::pruning_pair(*input, 0.5, false, &profile, options);
                require(actual.first.equals(expected.first) && actual.second.equals(expected.second),
                        "K selection policy changed the pruning pair");
                require(profile.k_selection_disabled_after_pass != 1,
                        "Automatic K selection judged the empty initial K");
                require(candidates[0] == profile.i_restriction_candidates && retained[0] == profile.i_restriction_kept &&
                        maximum[0] == profile.i_restriction_max && passes[0] == profile.i_iterations &&
                        candidates[1] == profile.k_restriction_candidates && retained[1] == profile.k_restriction_kept &&
                        maximum[1] == profile.k_restriction_max && passes[1] == profile.k_iterations,
                        "Restriction summaries disagree with per-pass traces when selection is skipped");
                if (mode == "never" || mode == "disabled") require(retained[1] > 0 && retained[1] == candidates[1],
                        "Skipped K selection must report the full family");
                if (mode == "never" || mode == "disabled") require(profile.k_adaptive_restriction.calls == 0,
                        "Disabled K selection still ran");
                if (mode == "disabled") require(profile.i_adaptive_restriction.calls == 0 && retained[0] == candidates[0],
                        "Skipped I selection must report the full family");
                if (mode == "always") require(profile.k_adaptive_restriction.calls == profile.k_iterations,
                        "Always K selection stopped early");
            }
        }
        check_projected_preimages();
        check_i_target_updates();
        check_k_image_columns<sd::Mat>();
        check_k_image_columns<gl::GridGradedSparseMatrix<double, 2, int>>();
        check_parallel_k();
        check_k_column_budget();
        check_worker_budget_handoff();
        check_adaptive_restriction_grades();
        check_coefficient_families_and_batches();
        check_other_dimensions<1>();
        check_other_dimensions<3>();
        check_composition_generators();
        check_budgeted_composition_certificates();
        check_elementary_composition_certificates();
        check_empty_hom_quotient();
        const std::filesystem::path fixtures(PRUNING_TEST_FIXTURE_DIR);
        for (int i = 1; i <= 4; ++i) {
            const auto path = fixtures / "tests_with_solutions" / ("test" + std::to_string(i) + ".scc");
            check_pruning(sd::Module(path.string()).presentation(), 0.5);
        }
        const sd::Module nonzero_k(std::string(PRUNING_TEST_PRESENTATIONS_DIR) + "/small_pres_with_nonzero_k_min_pres.firep");
        check_pruning(nonzero_k.presentation(), 0.5);
        check_pruning(nonzero_k.presentation(), 0.0);
        using Grid = gl::GridGradedSparseMatrix<double, 2, int>;
        check_pruning(Grid(nonzero_k.presentation()), 0.5);
        check_pruning(sd::convert_matrix_storage<gl::CSCStorage<int>>(nonzero_k.presentation()), 0.5);
        // A nonuniform physical grid exercises fractional shifts and reindexing.
        check_pruning(Grid(sd::Mat(0, 2, {}, {}, {{0.25, -2}, {1.25, -1}})), 0.5);
        // Every actual shifted map is zero, but the original lift quotient is
        // nonzero. Empty Q must still give K = ker(eta), not K = 0.
        check_pruning(sd::Mat(2, 2, {{0}, {1}}, {{0.5, 0}, {1.5, 0}}, {{0, 0}, {1, 0}}), 1.0);
        check_pruning(sd::Mat(0, 0, {}, {}, {}), 0.5);
        if (argc == 3) check_pruning(sd::Module(argv[1]).presentation(), std::stod(argv[2]), false);
        std::cout << "PASS: all 1024 small-fixture switch combinations, both I target modes, 1-4 threads, pruning pairs, exact isomorphism, grids and CSC\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}
