// Trace the production pruning path; stdout is flushed after every timer event.
#include "pruning.hpp"
#include "composition_options.hpp"
#include "process_memory_guard.hpp"
#include <cmath>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <map>
#include <sys/resource.h>

namespace sd = stable_decomposition;
using Clock = std::chrono::steady_clock;
using Field = sd::PruningTiming sd::PruningProfile::*;
constexpr std::pair<const char*, Field> fields[] = {
    {"total", &sd::PruningProfile::total},
    {"basis", &sd::PruningProfile::basis},
    {"end0", &sd::PruningProfile::end0},
    {"hom_quotient", &sd::PruningProfile::hom_quotient},
    {"composition", &sd::PruningProfile::composition},
    {"map_lifts", &sd::PruningProfile::map_lifts},
    {"i_phase", &sd::PruningProfile::i_phase},
    {"k_phase", &sd::PruningProfile::k_phase},
    {"i_target_prepare", &sd::PruningProfile::i_target_prepare},
    {"i_shift", &sd::PruningProfile::i_shift},
    {"i_adaptive_restriction", &sd::PruningProfile::i_adaptive_restriction},
    {"k_adaptive_restriction", &sd::PruningProfile::k_adaptive_restriction},
    {"i_image", &sd::PruningProfile::i_image},
    {"k_image", &sd::PruningProfile::k_image},
    {"i_preimage", &sd::PruningProfile::i_preimage},
    {"i_intersection", &sd::PruningProfile::i_intersection},
    {"k_preimage", &sd::PruningProfile::k_preimage},
    {"i_reduce", &sd::PruningProfile::i_reduce},
    {"i_cleanup", &sd::PruningProfile::i_cleanup},
    {"k_reduce", &sd::PruningProfile::k_reduce},
    {"i_equal", &sd::PruningProfile::i_equal},
    {"k_equal", &sd::PruningProfile::k_equal},
    {"k_sum", &sd::PruningProfile::k_sum},
    {"k_merge", &sd::PruningProfile::k_merge},
    {"k_updates", &sd::PruningProfile::k_updates},
    {"quotient", &sd::PruningProfile::quotient},
    {"presentation", &sd::PruningProfile::presentation},
    {"minimize", &sd::PruningProfile::minimize},
    {"i_map_lifts", &sd::PruningProfile::i_map_lifts},
    {"k_map_lifts", &sd::PruningProfile::k_map_lifts},
    {"k_shift", &sd::PruningProfile::k_shift},
    {"k_shift_reduce", &sd::PruningProfile::k_shift_reduce},
    {"i_merge_reduce", &sd::PruningProfile::i_merge_reduce},
    {"k_merge_reduce", &sd::PruningProfile::k_merge_reduce},
    {"k_preimage_reduce", &sd::PruningProfile::k_preimage_reduce},
    {"k_sum_reduce", &sd::PruningProfile::k_sum_reduce},
};

double number(const char* text) {
    std::size_t used = 0;
    const std::string value(text);
    const double result = std::stod(value, &used);
    if (used != value.size() || !std::isfinite(result) || result < 0)
        throw std::invalid_argument("Expected a finite nonnegative number");
    return result;
}

double peak_rss_mb() {
    rusage usage_info{};
    if (getrusage(RUSAGE_SELF, &usage_info)) throw std::runtime_error("Cannot read peak RSS");
#ifdef __APPLE__
    return usage_info.ru_maxrss / (1024.0 * 1024.0);
#else
    return usage_info.ru_maxrss / 1024.0;
#endif
}

int main(int argc, char** argv) {
    constexpr const char* usage =
        "Usage: pruning_torus_runtime INPUT.scc EPSILON_PERCENT THREADS MEMORY_MB [--generator-trace] [--standard-i|--fast-i] [--k-selection=auto|always|never] [--scaled-orbit] [--composition-generators|--no-composition-generators] [--filter-k-images|--no-filter-k-images] [--output-scc=PATH] [--composition-NAME=VALUE ...]\n"
        "Torus runtime trace v1; all-optimizations; hom_algorithm=optimised; threads=1 is serial; N>1 enables all compatible parallel paths; --scaled-seeds (default) | --no-scaled-seeds\n"
        "Generator size trace v1; parallel I/K groups follow the worker budget; Fast I keeps sequential I constraints; --standard-i fixes the target\n"
        "--amortize-i-reductions (default): exact minimization at 2x generator growth and group/pass end; --no-amortize-i-reductions restores per-map minimization\n";
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << usage << "Column storage: " << sd::column_storage << '\n';
        for (const auto& option : sd::composition_switch_options)
            std::cout << "--[no-]" << option.name << ": " << option.help << '\n';
        for (const auto& option : sd::composition_count_options)
            std::cout << "--" << option.name << "=N: " << option.help << '\n';
        return 0;
    }
    std::ostream report(std::cout.rdbuf());
    std::cout.rdbuf(std::cerr.rdbuf());
    report << std::setprecision(17);
    try {
        if (argc < 5) throw std::invalid_argument(usage);
        const double percentage = number(argv[2]), threads = number(argv[3]);
        if (threads < 1 || threads != std::trunc(threads) || threads > std::numeric_limits<int>::max())
            throw std::invalid_argument("THREADS must be a positive integer");
        sd::ProcessMemoryGuard memory(number(argv[4]));
        sd::PruningOptions options;
        bool generator_trace = false;
        std::string output_path;
        for (int i = 5; i < argc; ++i) {
            const std::string flag(argv[i]);
            if (flag == "--generator-trace") generator_trace = true;
            else if (flag == "--standard-i") options.i_fast = false;
            else if (flag == "--fast-i") options.i_fast = true;
            else if (flag == "--scaled-orbit") options.composition_budget.orbit_scale = true;
            else if (sd::parse_composition_switch(flag, options.composition_budget)) {}
            else if (flag.rfind("--k-selection=", 0) == 0) options.k_selection = flag.substr(14);
            else if (flag == "--composition-generators") options.composition_generators = true;
            else if (flag == "--no-composition-generators") options.composition_generators = false;
            else if (flag == "--filter-k-images") options.k_filter = true;
            else if (flag == "--no-filter-k-images") options.k_filter = false;
            else if (flag == "--amortize-i-reductions") options.i_reduce_batch = true;
            else if (flag == "--no-amortize-i-reductions") options.i_reduce_batch = false;
            else if (flag.rfind("--output-scc=", 0) == 0) output_path = flag.substr(13);
            else {
                const auto equal = flag.find('=');
                if (equal == std::string::npos) throw std::invalid_argument("Unknown option: " + flag);
                const auto name = flag.substr(0, equal), value = flag.substr(equal + 1);
                if (name == "--composition-orbit-seed-mode") {
                    if (value != "sum" && value != "random" && value != "hybrid")
                        throw std::invalid_argument("Invalid composition orbit seed mode");
                    options.composition_budget.orbit_seed_mode = value;
                } else if (!sd::parse_composition_count(name, value, options.composition_budget))
                    throw std::invalid_argument("Unknown option: " + flag);
            }
        }
        options.threads = static_cast<int>(threads);
        options.hom_algorithm = graded_linalg::HomAlgorithm::optimised; // Fixed A-1/2 protocol.
        std::cerr << "Column storage: " << sd::column_storage << "; threads=" << options.threads << '\n';
        sd::print_composition_options(std::cerr, options.composition_budget, options.composition_generators);
        const auto origin = Clock::now();
        const auto elapsed = [&] { return std::chrono::duration<double>(Clock::now() - origin).count(); };
        const auto load_start = elapsed();
        report << "STEP\tstart\tload_sort\t0\t1\t" << load_start << "\t0" << std::endl;
        sd::Module input(argv[1]);
        input.sort_compatibly();
        const auto epsilon = sd::epsilon_from_percent(input.presentation(), percentage);
        const auto load_end = elapsed();
        report << "STEP\tend\tload_sort\t0\t1\t" << load_end << '\t' << load_end - load_start << std::endl;
        report << "METRICS {\"epsilon_x\":" << epsilon[0] << ",\"epsilon_y\":" << epsilon[1]
               << ",\"threads\":" << options.threads
               << ",\"input_generators\":" << input.num_of_gens()
               << ",\"input_relations\":" << input.num_of_rels()
               << ",\"fast_i\":" << (options.i_fast ? "true" : "false")
               << ",\"parallel_i\":" << (options.parallel_i_enabled() ? "true" : "false")
               << ",\"parallel_k\":" << (options.parallel_k_enabled() ? "true" : "false")
               << ",\"composition_generators\":" << (options.composition_enabled() ? "true" : "false")
               << ",\"filter_k_images\":" << (options.k_filter ? "true" : "false")
               << ",\"amortize_i_reductions\":" << (options.i_reduce_batch ? "true" : "false") << "}" << std::endl;
        sd::PruningProfile profile;
        std::mutex trace_mutex;
        auto maps = [&](const char* stage, const char* phase, int pass,
                        std::size_t before, std::size_t after, double seconds) {
            report << "MAPS\t" << stage << '\t' << phase << '\t' << pass << '\t'
                   << before << '\t' << after << '\t' << seconds << std::endl;
        };
        profile.trace_restriction = [&](const char* phase, int pass, std::size_t before,
                                        std::size_t after, double seconds) {
            std::lock_guard<std::mutex> lock(trace_mutex);
            maps("adaptive", phase, pass, before, after, seconds);
        };
        std::array<std::size_t, std::size(fields)> calls{};
        std::map<std::thread::id, decltype(calls)> active_calls;
        if (generator_trace) profile.trace_generators = [&](const char* object, const char* stage,
                                                           int pass, std::size_t map, std::size_t count) {
            std::lock_guard<std::mutex> lock(trace_mutex);
            report << "GENERATORS\t" << object << '\t' << stage << '\t' << pass << '\t'
                   << map << '\t' << count << '\t' << elapsed() << std::endl;
        };
        profile.trace_step = [&](Field field, bool completed, double seconds) {
            for (std::size_t index = 0; index < std::size(fields); ++index) if (fields[index].second == field) {
                const auto& entry = fields[index];
                const std::string name(entry.first);
                const int pass = name == "i_phase" || name == "k_phase" ? 0 :
                    name.rfind("i_", 0) == 0 ? profile.i_iterations :
                    name.rfind("k_", 0) == 0 ? profile.k_iterations : 0;
                std::lock_guard<std::mutex> lock(trace_mutex);
                auto& call = active_calls[std::this_thread::get_id()][index];
                if (!completed) call = ++calls[index];
                report << "STEP\t" << (completed ? "end" : "start") << '\t' << name << '\t'
                       << pass << '\t' << call
                       << '\t' << elapsed() << '\t' << seconds << std::endl;
                if (completed && field == &sd::PruningProfile::basis) {
                    report << "METRICS {\"end_dimension\":" << profile.end_dimension
                           << ",\"hom_dimension\":" << profile.hom_dimension
                           << ",\"shift_image_dimension\":" << profile.shift_image_dimension
                           << ",\"quotient_dimension\":" << profile.quotient_dimension
                           << ",\"i_maps\":" << profile.i_maps << ",\"k_maps\":" << profile.k_maps
                           << ",\"peak_rss_mb\":" << peak_rss_mb() << "}" << std::endl;
                    const auto count = profile.original_maps;
                    if (profile.end0.calls)
                        maps("end0", "auxiliary", 0, 0, profile.end_dimension, profile.end0.seconds);
                    maps("hom_quotient", "both", 0, profile.hom_dimension, count, profile.hom_quotient.seconds);
                    if (!options.composition_enabled()) return;
                    maps("shared_setup", "both", 0, count, count, profile.composition_statistics[0].shared_setup_seconds);
                    const auto effective = graded_linalg::scaled_composition_seed_options(options.composition_budget, count);
                    for (int side = 0; side < 2; ++side) {
                        const auto& stats = profile.composition_statistics[side];
                        const char* phase = side ? "K" : "I";
                        maps("setup", phase, 0, count, count, stats.setup_seconds);
                        maps("certificates", phase, 0, count, stats.certificate_generators, stats.certificate_seconds);
                        // Keep the versioned trace labels stable for saved-run readers.
                        maps("lowering_products", phase, 0, stats.certificate_generators, stats.lowering_generators, stats.lowering_seconds);
                        maps("small_seeds", phase, 0, stats.nilpotent_generators, stats.structured_generators, stats.seed_seconds);
                        const auto final_count = side ? profile.k_maps : profile.i_maps;
                        maps("complement_orbit", phase, 0, stats.structured_generators, final_count, stats.orbit_seconds);
                        maps("output", phase, 0, final_count, final_count, stats.output_seconds);
                        maps("coordinate_setup_included", phase, 0, count, count, stats.coordinate_seconds);
                        report << "SEEDS\t" << phase << '\t' << effective.e0_orbit_trials
                               << '\t' << effective.e0_orbit_seed_terms << '\t' << effective.max_pair_visits
                               << '\t' << effective.max_product_terms
                               << '\t' << stats.certificate_visits << '\t' << stats.elementary_certificates
                               << '\t' << stats.pair_visits << '\t' << stats.products
                               << '\t' << stats.oversized_products << '\t' << stats.seeds << std::endl;
                        report << "ORBIT\t" << phase << '\t' << stats.orbit_round_limit
                               << '\t' << stats.orbit_seed_basis_limit << '\t' << stats.orbit_pair_visit_limit
                               << '\t' << stats.orbit_time_limit_ms << '\t' << stats.orbit_attempts
                               << '\t' << stats.orbit_pair_visits << '\t' << stats.orbit_products
                               << '\t' << stats.orbit_oversized_products << '\t' << stats.orbit_unaffordable_seeds
                               << '\t' << stats.orbit_seeds << '\t' << stats.structured_generators - final_count
                               << '\t' << stats.orbit_timed_out << '\t' << stats.orbit_seconds << std::endl;
                    }
                }
                return;
            }
        };
        // Match main.cpp's input-copy boundary as well as its actual implementation.
        auto output = sd::pruning(input, epsilon, false, &profile, options);
        report << "RESULT {\"pruning_seconds\":" << profile.total.seconds
               << ",\"epsilon_x\":" << epsilon[0] << ",\"epsilon_y\":" << epsilon[1]
               << ",\"threads\":" << options.threads << ",\"peak_rss_mb\":" << peak_rss_mb()
               << ",\"end_dimension\":" << profile.end_dimension
               << ",\"quotient_dimension\":" << profile.quotient_dimension
               << ",\"i_maps\":" << profile.i_maps << ",\"k_maps\":" << profile.k_maps
               << ",\"i_iterations\":" << profile.i_iterations << ",\"k_iterations\":" << profile.k_iterations
               << ",\"i_thread_budget_max\":" << profile.i_thread_budget_max
               << ",\"k_thread_budget_max\":" << profile.k_thread_budget_max
               << ",\"k_selection_disabled_after_pass\":" << profile.k_selection_disabled_after_pass
               << ",\"k_image_columns\":" << profile.k_image_columns
               << ",\"k_zero_columns\":" << profile.k_zero_columns
               << ",\"k_duplicate_columns\":" << profile.k_duplicate_columns
               << ",\"k_retained_columns\":" << profile.k_retained_columns
               << ",\"output_generators\":" << output.num_of_gens()
               << ",\"output_relations\":" << output.num_of_rels() << "}" << std::endl;
        if (!output_path.empty()) {
            std::ofstream stream(output_path);
            stream.exceptions(std::ios::failbit | std::ios::badbit);
            output.to_stream(stream);
        }
        sd::print_module_pruning_profile(std::cerr, profile, options);
    } catch (const std::exception& error) {
        std::cerr << error.what() << std::endl;
        return 1;
    }
}
