// The same module-pruning path and generator trace for two and three coordinates.
#include "pruning.hpp"
#include "process_memory_guard.hpp"
#include <grlina/matrices/coord.hpp>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <ctime>
#include <sys/resource.h>

namespace sd = stable_decomposition;

double random_awake_time() {
#ifdef __APPLE__
    return clock_gettime_nsec_np(CLOCK_UPTIME_RAW) * 1e-9;
#else
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
#endif
}

double random_peak_rss_mb() {
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage)) throw std::runtime_error("Cannot read peak RSS");
#ifdef __APPLE__
    return usage.ru_maxrss / (1024.0 * 1024.0);
#else
    return usage.ru_maxrss / 1024.0;
#endif
}

template<std::size_t Dimension, class Matrix = graded_linalg::CoordGradedSparseMatrix<double, Dimension, int>>
void run_random_trace(const std::string& path, double percentage, int threads, std::ostream& report) {
    using Module = graded_linalg::Module<Matrix>;
    const auto origin = random_awake_time();
    const auto elapsed = [&] { return random_awake_time() - origin; };
    Module input(path);
    input.sort_compatibly();
    typename Matrix::degree_type epsilon{};
    if (input.num_of_gens() + input.num_of_rels()) {
        const auto [lower, upper] = input.presentation().bounding_box();
        for (std::size_t a = 0; a < Dimension; ++a) epsilon[a] = (upper[a] - lower[a]) * percentage / 100;
    }
    sd::PruningOptions options;
    options.i_fast = false;
    options.threads = threads;
    options.hom_algorithm = graded_linalg::HomAlgorithm::optimised; // Fixed A-1/2 protocol.
    const auto metadata = [&] {
        report << "\"trace_clock\":\"awake\",\"parameters\":" << Dimension << ",\"epsilon\":[";
        for (std::size_t a = 0; a < Dimension; ++a) report << (a ? "," : "") << epsilon[a];
        report << "],\"epsilon_x\":" << epsilon[0] << ",\"epsilon_y\":" << epsilon[1];
        if constexpr (Dimension == 3) report << ",\"epsilon_z\":" << epsilon[2];
        report << ",\"threads\":" << options.threads << ",\"fast_i\":false"
               << ",\"trace_version\":5,\"hom_algorithm\":\"" << graded_linalg::hom_algorithm_name(options.hom_algorithm) << "\""
               << ",\"column_storage\":\"" << sd::column_storage << "\""
               << ",\"matrix_representation\":\"" << (Dimension == 2 ? "R2" : "coordinate") << "\""
               << std::boolalpha
               << ",\"parallel_i\":" << options.parallel_i_enabled() << ",\"parallel_k\":" << options.parallel_k_enabled()
               << ",\"single_solve_quotient\":" << options.q_direct
               << ",\"projected_preimages\":" << options.proj_solve
               << ",\"reuse_target_reductions\":" << options.i_target_reuse
               << ",\"amortize_reductions\":" << options.k_batch
               << ",\"amortize_i_reductions\":" << options.i_reduce_batch
               << ",\"adaptive_restriction\":" << options.restrict_maps
               << ",\"filter_k_images\":" << options.k_filter
               << ",\"k_selection\":\"" << options.k_selection << "\""
               << ",\"composition_generators\":" << options.composition_enabled()
               << ",\"scaled_seeds\":" << options.composition_budget.budget_scale
               << ",\"input_generators\":" << input.num_of_gens()
               << ",\"input_relations\":" << input.num_of_rels();
    };
    report << "METRICS {"; metadata(); report << "}" << std::endl;
    sd::PruningProfile profile;
    std::mutex mutex;
    std::array<double, 8> starts{};
    double pruning_awake_seconds = 0;
    profile.trace_generators = [&](const char* object, const char* stage, int pass, std::size_t map, std::size_t count) {
        std::lock_guard<std::mutex> lock(mutex);
        report << "GENERATORS\t" << object << '\t' << stage << '\t' << pass << '\t' << map
               << '\t' << count << '\t' << elapsed() << std::endl;
    };
    profile.trace_step = [&](auto field, bool completed, double) {
        using Field = sd::PruningTiming sd::PruningProfile::*;
        const std::pair<const char*, Field> fields[] = {{"basis", &sd::PruningProfile::basis},
            {"end0", &sd::PruningProfile::end0}, {"hom_quotient", &sd::PruningProfile::hom_quotient},
            {"composition", &sd::PruningProfile::composition}, {"map_lifts", &sd::PruningProfile::map_lifts},
            {"i_phase", &sd::PruningProfile::i_phase}, {"k_phase", &sd::PruningProfile::k_phase},
            {"total", &sd::PruningProfile::total}};
        for (std::size_t i = 0; i < std::size(fields); ++i) if (field == fields[i].second) {
            std::lock_guard<std::mutex> lock(mutex);
            const double now = elapsed();
            if (!completed) starts[i] = now;
            const double seconds = completed ? now - starts[i] : 0;
            if (completed && field == &sd::PruningProfile::total) pruning_awake_seconds = seconds;
            report << "STEP\t" << (completed ? "end" : "start") << '\t' << fields[i].first
                   << "\t0\t1\t" << now << '\t' << seconds << std::endl;
        }
    };
    const auto output = sd::pruning(std::move(input), epsilon, false, &profile, options);
    // input was moved; metadata for the input is already recorded above.
    report << "RESULT {\"pruning_seconds\":" << pruning_awake_seconds
           << ",\"pruning_wall_seconds\":" << profile.total.seconds
           << ",\"end_dimension\":" << profile.end_dimension << ",\"quotient_dimension\":" << profile.quotient_dimension
           << ",\"i_maps\":" << profile.i_maps << ",\"k_maps\":" << profile.k_maps
           << ",\"i_iterations\":" << profile.i_iterations << ",\"k_iterations\":" << profile.k_iterations
           << ",\"peak_rss_mb\":" << random_peak_rss_mb()
           << ",\"output_generators\":" << output.num_of_gens()
           << ",\"output_relations\":" << output.num_of_rels() << "}" << std::endl;
}

int main(int argc, char** argv) {
    const char* usage = "Usage: pruning_random_runtime INPUT.scc EPSILON_PERCENT THREADS MEMORY_MB\nRandom generator trace v5; awake elapsed preparation substeps; native R2 and coordinate R3; fixed-target I; recorded production defaults\n";
    if (argc == 2 && std::string(argv[1]) == "--help") { std::cout << usage; return 0; }
    std::ostream report(std::cout.rdbuf());
    std::cout.rdbuf(std::cerr.rdbuf());
    report << std::setprecision(17);
    try {
        if (argc != 5) throw std::invalid_argument(usage);
        const auto number = [](const char* text) {
            std::size_t used;
            const std::string value(text);
            const double result = std::stod(value, &used);
            if (used != value.size() || !std::isfinite(result) || result < 0)
                throw std::invalid_argument("Expected a finite nonnegative number");
            return result;
        };
        const double percentage = number(argv[2]), threads = number(argv[3]);
        if (threads < 1 || threads != std::trunc(threads) || threads > std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid thread count");
        sd::ProcessMemoryGuard guard(number(argv[4]));
        std::ifstream file(argv[1]);
        std::string header;
        int dimension = 0;
        if (!(file >> header >> dimension) || header != "scc2020") throw std::invalid_argument("Expected SCC input");
        if (dimension == 2) run_random_trace<2, sd::Mat>(argv[1], percentage, static_cast<int>(threads), report);
        else if (dimension == 3) run_random_trace<3>(argv[1], percentage, static_cast<int>(threads), report);
        else throw std::invalid_argument("Worker supports 2 and 3 parameters");
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
