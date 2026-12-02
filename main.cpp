#include "cli.hpp"
#include "pruning.hpp"
#include "utils.hpp"
#include "process_memory_guard.hpp"
#include <fstream>
#include <iostream>

using namespace stable_decomposition;
namespace fs = std::filesystem;

using InputMatrix = CliMatrix;
using InputModule = graded_linalg::Module<InputMatrix>;
using InputDegree = typename InputMatrix::degree_type;

int main(int argc, char** argv) {
    try {
        const auto options = parse_arguments(argc, argv, PRUNING_PARAMETER_COUNT);
        if (options.help) return 0;
        ProcessMemoryGuard memory(options.memory_limit_mb);
#if PRUNING_PARAMETER_COUNT != 2
        if (options.hilbert || options.old || options.compare)
            throw std::invalid_argument("--hilbert, --old and --compare require a two-parameter build");
#endif
#ifndef PRUNING_WITH_AIDA
        if (options.aida)
            throw std::runtime_error("AIDA support is unavailable in this build");
#endif

        // Read the input module and choose the pruning scale.
        InputModule input(options.input_file);
        input.sort_compatibly();
        std::optional<InputDegree> explicit_epsilon;
        if (options.epsilon_vector) {
            explicit_epsilon.emplace();
            std::copy(options.epsilon_vector->begin(), options.epsilon_vector->end(), explicit_epsilon->begin());
        }
        if (options.epsilon) {
            explicit_epsilon.emplace();
            explicit_epsilon->fill(*options.epsilon);
        }
        const auto epsilon = get_epsilon<InputMatrix>(explicit_epsilon, input.presentation(), options.epsilon_percent.value_or(1));

        // Optional images and decompositions share the output file's directory and stem.
        const fs::path output_path = options.output_file.empty()
            ? generate_output_path(options.input_file, epsilon) : options.output_file;
        if (!options.no_output && fs::weakly_canonical(output_path) == fs::weakly_canonical(options.input_file))
            throw std::invalid_argument("Choose an output path different from the input");
        auto output_prefix = output_path;
        output_prefix.replace_extension();
        if ((!options.no_output || options.hilbert || options.aida) && !output_path.parent_path().empty())
            fs::create_directories(output_path.parent_path());

        std::cout << "Computing pruning of " << options.input_file << " (epsilon=" << format_epsilon(epsilon) << ")\n";
        InputModule output;
#if PRUNING_PARAMETER_COUNT == 2
        if (options.compare) {
            output = compare_pruning(input, epsilon, output_prefix);
        } else if (options.old) {
            Mat presentation = input.presentation(); // Matrix pruning modifies its input.
            output = Module(pruning(presentation, epsilon, options.quick));
        } else {
#endif
            PruningProfile profile;
            output = pruning(input, epsilon, false, options.profile ? &profile : nullptr,
                             options.pruning_options);
            if (options.profile) {
                std::cout << "Column storage: " << column_storage << '\n';
                print_module_pruning_profile(std::cout, profile, options.pruning_options);
            }
#if PRUNING_PARAMETER_COUNT == 2
        }
#endif

        if (!options.no_output) {
            std::ofstream out(output_path);
            if (!out) throw std::runtime_error("Cannot write " + output_path.string());
            out.exceptions(std::ios::badbit | std::ios::failbit);
            output.to_stream(out);
            std::cout << "Saved to: " << (options.compare ? output_path.filename() : output_path).string() << '\n';
        }
#if PRUNING_PARAMETER_COUNT == 2
        if (options.hilbert)
            write_hilbert_images(input, output, output_prefix, options.image_size);
#endif
#ifdef PRUNING_WITH_AIDA
        if (options.aida)
            compare_decompositions(input, output, output_prefix, options.aida_output == "block-diagonal",
                                   options.pruning_options.threads);
#endif
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << "\nRun with --help for usage.\n";
        return 1;
    }
}
