#include <grlina/invariants/hilbert_function.hpp>
#include <doctest/doctest.h>
#include "epsilon.hpp"
#include "pruning.hpp"
#include "utils.hpp"
#include <limits>

TEST_CASE("epsilon percentages use each side and all presentation degrees") {
    using namespace stable_decomposition;
    Mat empty(0, 0, {}, {}, {});
    CHECK_FALSE(calculate_epsilon_from_matrix(empty).has_value());
    CHECK(get_epsilon(std::nullopt, empty) == Epsilon{0, 0});
    Mat point(0, 2, {}, {}, {{3,4}, {3,4}});
    CHECK(calculate_epsilon_from_matrix(point).value() == Epsilon{0, 0});
    Mat free(0, 2, {}, {}, {{-2,1}, {8,4}});
    CHECK(calculate_epsilon_from_matrix(free).value() == Epsilon{0.1, 0.03});
    Mat presentation(1, 1, {{0}}, {{2,20}}, {{-3,0}});
    CHECK(calculate_epsilon_from_matrix(presentation).value() == Epsilon{0.05, 0.2});
    CHECK(get_epsilon(std::nullopt, presentation, 2) == Epsilon{0.1, 0.4});
    CHECK(get_epsilon(Epsilon{0.7, 0.2}, presentation) == Epsilon{0.7, 0.2});
    CHECK(epsilon_from_percent(presentation, 0) == Epsilon{0, 0});
    Mat flat(0, 2, {}, {}, {{-5,4}, {95,4}});
    CHECK(epsilon_from_percent(flat, 1) == Epsilon{1, 0});
    Mat cols_only(2, 0, {{}, {}}, {{-1,4}, {1,8}}, {});
    CHECK(calculate_epsilon_from_matrix(cols_only).value() == Epsilon{0.02, 0.04});
    for (double invalid : {-1., std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()})
        CHECK_THROWS_AS(epsilon_from_percent(flat, invalid), std::invalid_argument);
}

TEST_CASE("anisotropic pruning agrees with rescaling coordinates") {
    using namespace stable_decomposition;
    // Stretch y by 10: epsilon (0.5, 5) must behave like (0.5, 0.5) before stretching.
    const Mat input(0, 2, {}, {}, {{0,0}, {1,10}});
    const Mat normal(0, 2, {}, {}, {{0,0}, {1,1}});
    const auto expected = pruning(Module(normal), 0.5);
    const Epsilon epsilon{0.5, 5};
    CHECK(pruning_shift(epsilon) == Epsilon{1, 10});
    for (bool quick : {false, true}) {
        Mat old_input = input, profiled_input = input;
        const auto old = pruning(old_input, epsilon, quick);
        PruningProfile profile;
        const auto measured = pruning_profiled(profiled_input, epsilon, quick, &profile);
        for (const auto& result : {Module(old), Module(measured), pruning(Module(input), epsilon, quick)}) {
            CHECK(result.presentation().row_degrees == graded_linalg::vec<Epsilon>{{1.5,15}, {1.5,15}});
            for (double x : {0., 0.5, 1., 1.5, 2.})
                for (double y : {0., 0.5, 1., 1.5, 2.})
                    CHECK(result.dimension_at({x, 10*y}) == expected.dimension_at({x, y}));
        }
    }
}

TEST_CASE("epsilon controls the doubled iteration shift and final half shift") {
    using namespace stable_decomposition;
    CHECK((pruning_shift(0.25) == graded_linalg::r2degree{0.5, 0.5}));
    // Free generators born at 0 and 1. The map early->late becomes available
    // exactly when 2*epsilon reaches 1, not when epsilon reaches 1.
    Mat births(0, 2, {}, {}, {{0,0}, {1,1}});
    CHECK(End_2epsilon_0(births, 0.25).empty());
    auto additional = End_2epsilon_0(births, 0.5);
    REQUIRE(additional.size() == 1);
    CHECK(additional[0].data == graded_linalg::array<int>({{1}, {}}));
    CHECK(End_d_0(births, 1.0)[0].data == additional[0].data);
    for (bool quick : {false, true}) {
        // Below the threshold: I is whole, K=0, and final translation is +epsilon.
        auto low = pruning(Module(births), 0.25, quick);
        CHECK(low.presentation().row_degrees == graded_linalg::vec<graded_linalg::r2degree>({{0.25,0.25}, {1.25,1.25}}));
        // At the threshold, invariance under the new map delays the first
        // generator to 1. Both surviving generators then translate to 1.5.
        auto pair = pruning_pair(births, 0.5, quick);
        CHECK(pair.second.get_num_cols() == 0);
        Mat expected_I(2, 2, {{0}, {1}}, {{1,1}, {1,1}}, births.row_degrees);
        CHECK(graded_linalg::present_same_submodule(births, pair.first, expected_I));
        auto high = pruning(Module(births), 0.5, quick);
        CHECK(high.presentation().row_degrees == graded_linalg::vec<graded_linalg::r2degree>({{1.5,1.5}, {1.5,1.5}}));
        CHECK(high.dimension_at({1.25,1.25}) == 0);
        CHECK(high.dimension_at({1.5,1.5}) == 2);
    }
}

TEST_CASE("epsilon validation and historical extractor aliases") {
    using namespace stable_decomposition;
    Mat free(0, 1, {}, {}, {{0,0}});
    for (double value : {-0.1, std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::quiet_NaN(),
                         std::numeric_limits<double>::max()}) {
        CHECK_THROWS_AS(pruning_shift(value), std::invalid_argument);
        CHECK_THROWS_AS(get_epsilon(Epsilon{0, value}, free), std::invalid_argument);
        CHECK_THROWS_AS(pruning_pair(free, value), std::invalid_argument);
    }
    CHECK(get_delta(Epsilon{0.25, 0.5}, free) == get_epsilon(Epsilon{0.25, 0.5}, free));
    CHECK(calculate_delta_from_matrix(free) == calculate_epsilon_from_matrix(free));
    CHECK(generate_output_path("dir/input.scc", 0.25) == "dir/input_pru0.2500.scc");
    CHECK(generate_output_path("dir/input.scc", Epsilon{0.25, 0.5}) == "dir/input_pru0.2500_0.5000.scc");
}

TEST_CASE("CLI stores epsilon with a historical delta spelling") {
    auto parse = [](std::vector<std::string> args) {
        std::vector<char*> argv;
        for (auto& arg : args) argv.push_back(arg.data());
        return parse_arguments(static_cast<int>(argv.size()), argv.data());
    };
    CHECK_FALSE(parse({"pruning", "input.scc"}).epsilon.has_value());
    CHECK(parse({"pruning", "input.scc", "--epsilon-percent", "2"}).epsilon_percent.value() == 2);
    CHECK(parse({"pruning", "--epsilon-vector", "0.1", "0.2", "input.scc"}).epsilon_vector.value()
          == std::vector<double>{0.1, 0.2});
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-vector", "0.1"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-vector", "0.1", "0.2", "0.3"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-vector", "0.1", "-1"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-percent", "-1"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-percent", "1", "--epsilon", "0.2"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon-percent", "1", "--epsilon-vector", "0.1", "0.2"}));
    CHECK(parse({"pruning", "input.scc", "--epsilon", "0.125"}).epsilon.value() == 0.125);
    CHECK(parse({"pruning", "input.scc", "--delta", "0.125"}).epsilon.value() == 0.125);
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--epsilon", "0.2junk"}));
    auto flexible = parse({"pruning", "--epsilon=0.25", "--hilbert", "input.scc", "--aida", "-o", "out.scc"});
    CHECK(flexible.epsilon.value() == 0.25);
    CHECK(flexible.hilbert);
    CHECK(flexible.aida);
    CHECK(flexible.output_file == "out.scc");
    CHECK_THROWS(parse({"pruning", "input.scc", "--unknown"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--image-size", "0"}));
    CHECK(parse({"pruning", "input.scc", "--old"}).old);
    CHECK(parse({"pruning", "input.scc", "--compare"}).compare);
    CHECK(parse({"pruning", "input.scc", "--old", "--quick"}).quick);
    CHECK_THROWS(parse({"pruning", "input.scc", "--old", "--compare"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--quick"}));
    using graded_linalg::HomAlgorithm;
    const auto defaults = parse({"pruning", "input.scc"}).pruning_options;
    CHECK(defaults.threads == 1);
    CHECK(parse({"pruning", "input.scc", "--threads", "1"}).pruning_options.threads == 1);
    CHECK(parse({"pruning", "input.scc", "--threads", "3"}).pruning_options.threads == 3);
    CHECK(defaults.hom_algorithm == HomAlgorithm::hom_exactness);
    CHECK_FALSE(defaults.parallel_hom_exactness);
    CHECK(defaults.effective_hom_algorithm() == HomAlgorithm::hom_exactness);
    CHECK(parse({"pruning", "input.scc", "--threads", "3"}).pruning_options.effective_hom_algorithm()
          == HomAlgorithm::hom_exactness);
    CHECK(parse({"pruning", "input.scc", "--threads", "3", "--hom-algorithm", "optimised"})
              .pruning_options.effective_hom_algorithm() == HomAlgorithm::optimised);
    CHECK(parse({"pruning", "input.scc", "--threads", "1", "--hom-algorithm", "optimised", "--parallel-hom-exactness"})
              .pruning_options.effective_hom_algorithm() == HomAlgorithm::optimised);
    CHECK(parse({"pruning", "input.scc", "--threads", "3", "--hom-algorithm", "full-restriction"})
              .pruning_options.effective_hom_algorithm() == HomAlgorithm::full_restriction);
    CHECK(parse({"pruning", "input.scc", "--threads", "3", "--hom-algorithm", "optimised", "--parallel-hom-exactness"})
              .pruning_options.effective_hom_algorithm() == HomAlgorithm::hom_exactness);
    CHECK(defaults.proj_solve);
    CHECK(defaults.i_pre_int);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-i-pre-int"}).pruning_options.i_pre_int);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-thm32"}).pruning_options.thm32);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-proj-solve"}).pruning_options.proj_solve);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-q-direct"}).pruning_options.q_direct);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-restrict"}).pruning_options.restrict_maps);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-nilpotent"}).pruning_options.composition_budget.nilpotent);
    CHECK_FALSE(parse({"lopper", "input.scc", "--no-e0-orbit"}).pruning_options.composition_budget.e0_orbit);
    CHECK(parse({"lopper", "input.scc", "--i-fast"}).pruning_options.i_fast);
    CHECK(parse({"lopper", "input.scc", "--parallelise", "4"}).pruning_options.threads == 4);
    CHECK(parse({"lopper", "input.scc", "--parallelise", "4", "--no-parallelise"}).pruning_options.threads == 1);
    CHECK(parse({"lopper", "input.scc", "--no-parallelise", "--parallelise", "4"}).pruning_options.threads == 4);
    CHECK(defaults.thm32);
    CHECK(defaults.composition_generators);
    CHECK(defaults.composition_budget.nilpotent_reduction);
    CHECK_FALSE(defaults.composition_budget.e0_broad_orbit);
    CHECK(defaults.composition_budget.certificates_enabled());
    CHECK_FALSE(defaults.composition_budget.lowering_enabled());
    CHECK(defaults.composition_budget.seeds_enabled());
    CHECK_FALSE(defaults.composition_budget.orbit_enabled());
    CHECK(defaults.composition_budget.orbit_rounds == 0);
    CHECK(defaults.composition_budget.orbit_seed_mode == "hybrid");
    const auto tuned = parse({"pruning", "input.scc", "--composition-orbit-rounds", "6",
        "--composition-orbit-seed-mode=random", "--composition-orbit-min-gain", "10",
        "--composition-orbit-patience", "2", "--composition-orbit-random-seed", "42",
        "--composition-nilpotent-seeds", "32", "--composition-nilpotent-rounds", "16",
        "--composition-certificate-visits", "128",
        "--all-optimizations"}).pruning_options;
    CHECK(tuned.composition_budget.orbit_rounds == 6);
    CHECK(tuned.composition_budget.orbit_seed_mode == "random");
    CHECK(tuned.composition_budget.orbit_min_gain == 10);
    CHECK(tuned.composition_budget.orbit_patience == 2);
    CHECK(tuned.composition_budget.orbit_random_seed == 42);
    CHECK(tuned.composition_budget.e0_orbit_trials == 32);
    CHECK(tuned.composition_budget.nilpotent_sample_rounds == 16);
    CHECK(tuned.composition_budget.nilpotent_visits == 128);
    CHECK(parse({"pruning", "input.scc", "--composition-certificate-visits=0"})
              .pruning_options.composition_budget.nilpotent_visits == 0);
    CHECK(tuned.composition_budget.nilpotent_reduction);
    CHECK(tuned.composition_budget.e0_broad_orbit);
    for (const auto* value : {"-1", "1.5", "18446744073709551616", "abc"})
        CHECK_THROWS(parse({"pruning", "input.scc", "--composition-orbit-rounds", value}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--composition-orbit-seed-mode=invalid"}));
    const auto nilpotent_only = parse({"pruning", "input.scc", "--no-complement-orbit-generators"}).pruning_options;
    CHECK(nilpotent_only.composition_budget.nilpotent_reduction);
    CHECK_FALSE(nilpotent_only.composition_budget.e0_broad_orbit);
    const auto orbit_only = parse({"pruning", "input.scc", "--no-nilpotent-reduction",
                                  "--composition-orbit-rounds", "12"}).pruning_options;
    CHECK_FALSE(orbit_only.composition_budget.nilpotent_reduction);
    CHECK(orbit_only.composition_budget.e0_broad_orbit);
    CHECK_FALSE(parse({"pruning", "input.scc", "--composition-orbit-rounds", "12",
                       "--no-complement-orbit-generators"}).pruning_options.composition_budget.orbit_enabled());
    CHECK(parse({"pruning", "input.scc", "--no-complement-orbit-generators",
                 "--composition-orbit-rounds", "12"}).pruning_options.composition_budget.orbit_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--complement-orbit-generators",
                       "--composition-orbit-rounds", "0"}).pruning_options.composition_budget.orbit_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--composition-nilpotent-rounds", "8",
                       "--no-composition-lowering"}).pruning_options.composition_budget.lowering_enabled());
    CHECK(parse({"pruning", "input.scc", "--no-composition-lowering",
                 "--composition-nilpotent-rounds", "8"}).pruning_options.composition_budget.lowering_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--composition-lowering"})
                .pruning_options.composition_budget.lowering_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--no-composition-certificates", "--no-composition-seeds"})
                .pruning_options.composition_enabled());
    const auto actions_without_nilpotent = parse({"pruning", "input.scc", "--no-nilpotent-reduction"}).pruning_options;
    CHECK(actions_without_nilpotent.composition_enabled());
    CHECK(actions_without_nilpotent.composition_budget.seeds_enabled());
    CHECK_FALSE(actions_without_nilpotent.composition_budget.nilpotent_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--no-nilpotent-reduction",
                       "--no-structured-action-generators", "--no-broad-action-generators"}).pruning_options.composition_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--no-nilpotent-certificates"})
                .pruning_options.composition_budget.certificates_enabled());
    CHECK(parse({"pruning", "input.scc", "--composition-nilpotent-rounds", "8", "--nilpotent-products"})
                .pruning_options.composition_budget.lowering_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--composition-orbit-rounds", "12", "--no-broad-action-generators"})
                .pruning_options.composition_budget.orbit_enabled());
    CHECK_FALSE(parse({"pruning", "input.scc", "--no-structured-action-generators"})
                .pruning_options.composition_budget.seeds_enabled());
    const auto named_counts = parse({"pruning", "input.scc", "--nilpotent-product-rounds", "8",
        "--broad-action-rounds", "12", "--structured-action-trials", "7",
        "--structured-action-seed-terms", "65", "--composition-pair-visits", "64",
        "--composition-product-terms", "63", "--broad-action-seed-mode", "random"}).pruning_options.composition_budget;
    CHECK(named_counts.nilpotent_sample_rounds == 8);
    CHECK(named_counts.orbit_rounds == 12);
    CHECK(named_counts.e0_orbit_trials == 7);
    CHECK(named_counts.e0_orbit_seed_terms == 65);
    CHECK(named_counts.max_pair_visits == 64);
    CHECK(named_counts.max_product_terms == 63);
    CHECK_THROWS(parse({"pruning", "input.scc", "--composition-products", "64"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--structured-action-seed-basis", "64"}));
    for (const auto* flag : {"--structured-action-trials", "--structured-action-seed-terms",
                             "--composition-pair-visits", "--composition-product-terms"}) {
        CHECK_FALSE(parse({"pruning", "input.scc", flag, "0"}).pruning_options.composition_budget.seeds_enabled());
        for (const auto* invalid : {"-1", "1.5", "18446744073709551616"})
            CHECK_THROWS(parse({"pruning", "input.scc", flag, invalid}));
    }
    CHECK(named_counts.orbit_seed_mode == "random");
    CHECK(defaults.k_batch);
    CHECK(defaults.restrict_maps);
    CHECK(defaults.i_target_reuse);
    CHECK(defaults.q_direct);
    CHECK_FALSE(defaults.i_fast);
    CHECK(parse({"pruning", "input.scc", "--update-i-target"}).pruning_options.i_fast);
    const auto serial = parse({"pruning", "input.scc", "--threads", "1"}).pruning_options;
    CHECK_FALSE(serial.parallel_i_enabled());
    CHECK_FALSE(serial.parallel_k_enabled());
    const auto parallel = parse({"pruning", "input.scc", "--threads", "4"}).pruning_options;
    CHECK(parallel.parallel_i_enabled());
    CHECK(parallel.parallel_k_enabled());
    const auto fast_parallel = parse({"pruning", "input.scc", "--threads", "4", "--update-i-target"}).pruning_options;
    CHECK(fast_parallel.i_fast);
    CHECK_FALSE(fast_parallel.parallel_i_enabled());
    CHECK(fast_parallel.parallel_k_enabled());
    CHECK_THROWS(parse({"pruning", "input.scc", "--parallel-i"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--no-parallel-k"}));
    CHECK_FALSE(parse({"pruning", "input.scc", "--no-update-i-target"}).pruning_options.i_fast);
    CHECK(parse({"pruning", "input.scc", "--no-update-i-target", "--all-optimizations"})
              .pruning_options.i_fast);
    CHECK_THROWS(parse({"pruning", "input.scc", "--old", "--update-i-target"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--compare", "--update-i-target"}));
    CHECK(parse({"pruning", "input.scc", "--single-solve-quotient"}).pruning_options.q_direct);
    CHECK(parse({"pruning", "input.scc", "--no-single-solve-quotient", "--all-optimizations"})
              .pruning_options.q_direct);
    const auto disabled = parse({"pruning", "input.scc", "--no-projected-preimages",
        "--no-composition-generators", "--no-amortize-reductions", "--no-adaptive-restriction",
        "--no-reuse-target-reductions", "--no-single-solve-quotient"}).pruning_options;
    CHECK_FALSE(disabled.proj_solve);
    CHECK(disabled.thm32);
    CHECK_FALSE(disabled.composition_generators);
    CHECK_FALSE(disabled.k_batch);
    CHECK_FALSE(disabled.restrict_maps);
    CHECK_FALSE(disabled.i_target_reuse);
    CHECK_FALSE(disabled.q_direct);
    CHECK(disabled.hom_algorithm == HomAlgorithm::hom_exactness);
    for (const auto* removed : {"--dense-kernel-pivots", "--no-dense-kernel-pivots", "--fuse-i-preimage", "--no-fuse-i-preimage", "--defer-k-image-minimization",
                              "--no-defer-k-image-minimization", "--throttle-progress", "--no-throttle-progress"})
        CHECK_THROWS(parse({"pruning", "input.scc", removed}));
    for (auto algorithm : {HomAlgorithm::optimised, HomAlgorithm::full_restriction, HomAlgorithm::hom_exactness}) {
        const std::string name = graded_linalg::hom_algorithm_name(algorithm);
        CHECK(parse({"pruning", "input.scc", "--hom-algorithm", name}).pruning_options.hom_algorithm == algorithm);
        CHECK(parse({"pruning", "input.scc", "--all-optimizations", "--hom-algorithm", name})
                  .pruning_options.hom_algorithm == algorithm);
    }
    CHECK_FALSE(parse({"lopper", "input.scc", "--full-end-space"}).pruning_options.thm32);
    CHECK(parse({"lopper", "input.scc", "--full-end-space", "--all-optimizations"}).pruning_options.thm32);
    CHECK_THROWS(parse({"pruning", "input.scc", "--hom-algorithm", "unknown"}));
    CHECK_THROWS(parse({"pruning", "input.scc", "--hom-algorithm"}));
}

TEST_CASE("CLI epsilon handling follows the configured parameter count") {
    std::vector<std::string> args{"pruning", "input.scc", "--epsilon-vector", "0.1", "0.2", "0.3"};
    std::vector<char*> argv;
    for (auto& arg : args) argv.push_back(arg.data());
    CHECK(parse_arguments(static_cast<int>(argv.size()), argv.data(), 3).epsilon_vector.value()
          == std::vector<double>{0.1, 0.2, 0.3});
    CHECK_THROWS(parse_arguments(static_cast<int>(argv.size()), argv.data(), 4));
    CHECK(generate_output_path("dir/input.scc", std::array<double, 3>{0.25, 0.5, 0.75})
          == "dir/input_pru0.2500_0.5000_0.7500.scc");
    using Coordinates = graded_linalg::CoordGradedSparseMatrix<double, 3, int>;
    using Grid = graded_linalg::GridGradedSparseMatrix<double, 3, int>;
    Coordinates matrix(1, 1, {{0}}, {{2,20,30}}, {{-3,0,0}});
    CHECK(stable_decomposition::epsilon_from_percent(matrix, 2) == std::array<double, 3>{0.1, 0.4, 0.6});
    CHECK(stable_decomposition::epsilon_from_percent(Grid(matrix), 2) == std::array<double, 3>{0.1, 0.4, 0.6});
}

TEST_CASE("pruning profiles count actual passes and operations without changing results") {
    using namespace stable_decomposition;
    Mat births(0, 2, {}, {}, {{0,0}, {1,1}});
    for (double epsilon : {0.0, 0.5}) {
        PruningProfile old_profile, new_profile;
        auto matrix_input = births;
        Mat old_result = pruning_profiled(matrix_input, epsilon, false, &old_profile);
        Module new_result = pruning(Module(births), epsilon, false, &new_profile);
        auto plain_input = births;
        Mat old_plain = pruning(plain_input, epsilon, false);
        Module new_plain = pruning(Module(births), epsilon, false);
        CHECK(old_result.data == old_plain.data);
        CHECK(old_result.row_degrees == old_plain.row_degrees);
        CHECK(old_result.col_degrees == old_plain.col_degrees);
        CHECK(new_result.presentation().data == new_plain.presentation().data);
        CHECK(new_result.presentation().row_degrees == new_plain.presentation().row_degrees);
        CHECK(new_result.presentation().col_degrees == new_plain.presentation().col_degrees);
        const int i_passes = epsilon == 0 ? 0 : 2;
        const int k_passes = epsilon == 0 ? 0 : 1;
        for (const auto* p : {&old_profile, &new_profile}) {
            CHECK(p->total.calls == 1);
            CHECK(p->basis.calls == 1);
            CHECK(p->presentation.calls == 1);
            CHECK(p->minimize.calls == 1);
            CHECK(p->i_iterations == i_passes);
            CHECK(p->k_iterations == k_passes);
            CHECK(p->i_equal.calls == i_passes);
            CHECK(p->k_equal.calls == k_passes);
            // Q=0 computes ker(eta) directly, outside the iteration loops.
            CHECK(p->k_preimage.calls == 1);
            CHECK(p->total.seconds >= std::max(p->i_phase.seconds, p->k_phase.seconds));
        }
        // The single additional map is redundant in the second I pass;
        // default adaptive restriction skips that preimage in module pruning.
        CHECK(old_profile.i_preimage.calls == i_passes);
        CHECK(new_profile.i_preimage.calls == (epsilon == 0 ? 0 : 1));
        CHECK(old_profile.i_intersection.calls == 0);
        CHECK(new_profile.i_intersection.calls == 0);
    }
}

TEST_CASE("instrumented matrix copy agrees with original on a presented module") {
    using namespace stable_decomposition;
    for (double epsilon : {0.01, 0.5}) {
        Mat original_input(PRUNING_TEST_FIXTURE_DIR "/test1.scc");
        Mat profiled_input = original_input;
        PruningProfile profile;
        Mat original = pruning(original_input, epsilon, false);
        Mat measured = pruning_profiled(profiled_input, epsilon, false, &profile);
        CHECK(measured.data == original.data);
        CHECK(measured.row_degrees == original.row_degrees);
        CHECK(measured.col_degrees == original.col_degrees);
    }
}
