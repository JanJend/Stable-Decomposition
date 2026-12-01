#include "utils.hpp"
#include "types.hpp"
#include "composition_options.hpp"
#if __has_include(<CLI11.hpp>)
#include <CLI11.hpp>
#else
#include <CLI/CLI.hpp>
#endif
#include <cmath>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <filesystem>  
#include <stdexcept>

ProgramOptions parse_arguments(int argc, char** argv, int parameters) {
    if (parameters < 1) throw std::invalid_argument("Parameter count must be positive");
    ProgramOptions opts;
    CLI::App app{"lopper: prune a " + std::to_string(parameters) + "-parameter persistence module: SCC input -> SCC output."};
    app.set_version_flag("-v,--version", "lopper " PRUNING_VERSION);
    app.add_option("input", opts.input_file, "Input SCC presentation or projective resolution")->required();
    auto* scalar = app.add_option("-e,--epsilon,--delta", opts.epsilon,
                   "Absolute diagonal epsilon: use E in every coordinate");
    auto* percent = app.add_option("--epsilon-percent", opts.epsilon_percent,
                   "Percentage of each generator/relation bounding-box side (default: 1)")->excludes(scalar);
    std::vector<double> epsilon_vector;
    app.add_option("--epsilon-vector", epsilon_vector,
                   "Absolute epsilon coordinates: exactly " + std::to_string(parameters) + " values")
        ->expected(parameters)->excludes(scalar)->excludes(percent);
    app.add_option("-o,--output", opts.output_file, "Output SCC path (default: <input>_pru<epsilon>.scc)");
    app.add_flag("--hilbert", opts.hilbert, "Save input/output Hilbert PNGs with shared axes and colour scale");
    auto* aida = app.add_flag("--aida", opts.aida, "Decompose input/output with AIDA; save decompositions and comparison");
    app.add_option("--aida-output", opts.aida_output,
                   "Decomposition files of --aida: sccsum (one presentation per summand, default) or block-diagonal "
                   "(the block-diagonalised presentation and a .summands index, like AIDA's -d)")
        ->check(CLI::IsMember({"sccsum", "block-diagonal"}))->needs(aida);
    auto* old = app.add_flag("--old", opts.old, "Use the original matrix pruning implementation");
    auto* compare = app.add_flag("--compare", opts.compare, "Compare matrix/module pruning timings and output invariants (including AIDA when built in); save the module result")
        ->excludes(old);
    app.add_flag("--quick", opts.quick, "Use the original matrix algorithm's quick mode (requires --old)")->needs(old);
    app.add_flag("--profile", opts.profile, "Print module pruning operation timings")
        ->excludes(old)->excludes(compare);
    app.add_option("--parallelise,--threads", opts.pruning_options.threads,
                   "Module: sole parallelism control; 1 = serial, N > 1 = all compatible parallel paths with N total workers (default: 1)")
        ->check(CLI::PositiveNumber)->trigger_on_parse()->excludes(old)->excludes(compare);
    app.add_flag_function("--no-parallelise", [&](std::int64_t) { opts.pruning_options.threads = 1; },
                          "Parallelise off: use one worker")->trigger_on_parse()->excludes(old)->excludes(compare);
    app.add_flag("--proj-solve,!--no-proj-solve,--projected-preimages,!--no-projected-preimages", opts.pruning_options.proj_solve,
                 "Module: track only needed kernel coordinates (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--i-pre-int,!--no-i-pre-int", opts.pruning_options.i_pre_int,
                 "IPreInt: fuse I preimage and intersection (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--composition-generators,!--no-composition-generators", opts.pruning_options.composition_generators,
                 "Module: use certified composition generators of the Hom quotient (default: on)")->excludes(old)->excludes(compare);
    for (const auto& option : stable_decomposition::composition_switch_options) {
        const auto canonical = stable_decomposition::composition_option_name(option.name);
        auto names = "--" + canonical + ",!--no-" + canonical;
        if (canonical != option.name) names += ",--" + std::string(option.name) + ",!--no-" + option.name;
        if (option.alias) names += ",--" + std::string(option.alias) + ",!--no-" + option.alias;
        app.add_flag(names,
                     opts.pruning_options.composition_budget.*(option.member), option.help)
            ->trigger_on_parse()->excludes(old)->excludes(compare);
    }
    app.add_flag("--orbit-scale,!--no-orbit-scale,--scaled-orbit", opts.pruning_options.composition_budget.orbit_scale,
                 "Module: exploratory size-dependent bounded orbit seeds and budgets, capped at 5 seconds per side")
        ->excludes(old)->excludes(compare);
    for (const auto& option : stable_decomposition::composition_count_options)
        app.add_option_function<std::size_t>("--" + stable_decomposition::composition_option_name(option.name) +
            (stable_decomposition::composition_option_name(option.name) != option.name ? ",--" + std::string(option.name) : "") +
            (option.alias ? ",--" + std::string(option.alias) : ""),
            [&, option](std::size_t count) {
                stable_decomposition::set_composition_count(option, count, opts.pruning_options.composition_budget);
            }, option.help)->trigger_on_parse()->check(CLI::NonNegativeNumber)->excludes(old)->excludes(compare);
    app.add_option("--e0-broad-orbit-seed-mode,--broad-action-seed-mode,--composition-orbit-seed-mode", opts.pruning_options.composition_budget.orbit_seed_mode,
                   "Orbit candidates: sum, random, hybrid (alternating broad/random; default)")
        ->check(CLI::IsMember({"sum", "random", "hybrid"}))->excludes(old)->excludes(compare);
    app.add_flag("--k-batch,!--no-k-batch,--amortize-reductions,!--no-amortize-reductions", opts.pruning_options.k_batch,
                 "Module: batch K image sums before reducing generators (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--i-reduce-batch,!--no-i-reduce-batch,--amortize-i-reductions,!--no-amortize-i-reductions", opts.pruning_options.i_reduce_batch,
                 "Module: minimize I at 2x generator growth and group/pass end (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--k-filter,!--no-k-filter,--filter-k-images,!--no-filter-k-images", opts.pruning_options.k_filter,
                 "Module: discard zero/graded-duplicate K columns and batch by retained columns (default: on; supersedes amortize-reductions)")->excludes(old)->excludes(compare);
    app.add_flag("--thm32,!--no-thm32,!--full-end-space", opts.pruning_options.thm32,
                 "Thm32: quotient shifted End by the canonical shift image of End_0 (default: on)")->excludes(old)->excludes(compare);
    std::string hom_algorithm = "optimised";
    auto* hom_algorithm_option = app.add_option("--hom-algorithm", hom_algorithm,
                   "Module Hom algorithm: optimised (A-1/2, default), hom-exactness (B), full-restriction (A); "
                   "an explicit choice also applies with more than one worker")
        ->check(CLI::IsMember({"optimised", "full-restriction", "hom-exactness"}))
        ->excludes(old)->excludes(compare);
    auto* parallel_hom_option = app.add_flag("--parallel-hom-exactness,!--no-parallel-hom-exactness",
                 opts.pruning_options.parallel_hom_exactness,
                 "Module: with --threads > 1, solve Hom with B (hom-exactness), whose local cokernels run in parallel "
                 "(default: on unless --hom-algorithm is given)")->excludes(old)->excludes(compare);
    app.add_flag("--restrict,!--no-restrict,--adaptive-restriction,!--no-adaptive-restriction", opts.pruning_options.restrict_maps,
                 "Module: remove dependent restrictions in each I/K pass (default: on)")->excludes(old)->excludes(compare);
    app.add_option("--k-selection", opts.pruning_options.k_selection,
                   "K adaptive selection: auto stops when estimated savings do not cover selection cost (default); always; never")
        ->check(CLI::IsMember({"auto", "always", "never"}))->excludes(old)->excludes(compare);
    app.add_flag("--i-target-reuse,!--no-i-target-reuse,--reuse-target-reductions,!--no-reuse-target-reductions", opts.pruning_options.i_target_reuse,
                 "Module: reduce I target generators once per target (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--q-direct,!--no-q-direct,--single-solve-quotient,!--no-single-solve-quotient", opts.pruning_options.q_direct,
                 "Module: compute the Hom quotient in one A-1/2 solve (default: on)")->excludes(old)->excludes(compare);
    app.add_flag("--i-fast,!--no-i-fast,--update-i-target,!--no-update-i-target", opts.pruning_options.i_fast,
                 "Module: fast I, refresh the shift image of I before each map (default: off, fixed per pass)")->excludes(old)->excludes(compare);
    bool all_optimizations = false;
    app.add_flag("--all-optimizations", all_optimizations, "Module: enable all optional optimizations, including fast I, and the Hom quotient; keep the selected Hom algorithm and search budgets")
        ->excludes(old)->excludes(compare);
    app.add_option("--image-size", opts.image_size, "Hilbert heatmap size in pixels (default: 500)")
        ->check(CLI::Range(128, 2048));
    app.add_flag("--no-output", opts.no_output, "Skip the pruned SCC (optional images/comparison are still saved)");
    app.add_option("--memory-limit-mb", opts.memory_limit_mb,
                   "Sample peak RSS and stop above this many MiB (0 disables the limit)")
        ->check(CLI::Range(0.0, 1e9));
    app.footer(std::string("Column storage: ") + stable_decomposition::column_storage + "\n"
               "Options may appear before or after the input; --option=value is supported.\n"
               "Example: lopper input.scc -e 0.05 --hilbert --aida -o results/pruned.scc");
    try {
        app.parse(argc, argv);
    } catch (const CLI::Success& message) {
        app.exit(message);
        opts.help = true;
        return opts;
    } catch (const CLI::ParseError& error) {
        throw std::invalid_argument(error.what());
    }
    if (opts.epsilon && (!std::isfinite(*opts.epsilon) || *opts.epsilon < 0 || !std::isfinite(2 * *opts.epsilon)))
        throw std::invalid_argument("epsilon and 2*epsilon must be finite and nonnegative");
    if (opts.epsilon_percent && (!std::isfinite(*opts.epsilon_percent) || *opts.epsilon_percent < 0))
        throw std::invalid_argument("epsilon percentage must be finite and nonnegative");
    if (!epsilon_vector.empty()) {
        for (double component : epsilon_vector) (void)stable_decomposition::pruning_shift(component);
        opts.epsilon_vector = std::move(epsilon_vector);
    }
    using graded_linalg::HomAlgorithm;
    opts.pruning_options.hom_algorithm = hom_algorithm == "full-restriction" ? HomAlgorithm::full_restriction
        : hom_algorithm == "hom-exactness" ? HomAlgorithm::hom_exactness : HomAlgorithm::optimised;
    if (hom_algorithm_option->count() && !parallel_hom_option->count())
        opts.pruning_options.parallel_hom_exactness = false;
    if (all_optimizations) {
        auto& options = opts.pruning_options;
        options.proj_solve = options.composition_generators = options.k_batch = true;
        options.i_pre_int = true;
        options.restrict_maps = options.i_target_reuse = true;
        options.q_direct = true;
        options.i_fast = true;
        options.composition_budget.nilpotent_reduction = true;
        options.composition_budget.nilpotent = options.composition_budget.e0_orbit = true;
        options.composition_budget.nilpotent_sample = options.composition_budget.nilpotent_sample_rounds != 0;
        options.composition_budget.e0_broad_orbit = options.composition_budget.orbit_rounds != 0;
        options.thm32 = true;
    }
    return opts;
}

std::string generate_output_path(const std::string& input, double epsilon) {
    std::filesystem::path p(input);
    std::ostringstream suffix;
    suffix << "_pru" << std::fixed << std::setprecision(4) << epsilon;
    
    std::string new_name = p.stem().string() + suffix.str() + ".scc";
    return (p.parent_path() / new_name).string();
}

std::string generate_output_path(const std::string& input, const stable_decomposition::Epsilon& epsilon) {
    return generate_output_path(input, std::vector<double>(epsilon.begin(), epsilon.end()));
}

std::string generate_output_path(const std::string& input, const std::vector<double>& epsilon) {
    if (epsilon.empty()) throw std::invalid_argument("Epsilon needs at least one coordinate");
    if (std::all_of(epsilon.begin(), epsilon.end(), [&](double value) { return value == epsilon.front(); }))
        return generate_output_path(input, epsilon.front());
    const std::filesystem::path p(input);
    std::ostringstream suffix;
    suffix << "_pru" << std::fixed << std::setprecision(4);
    for (std::size_t i = 0; i < epsilon.size(); ++i) suffix << (i ? "_" : "") << epsilon[i];
    return (p.parent_path() / (p.stem().string() + suffix.str() + ".scc")).string();
}
