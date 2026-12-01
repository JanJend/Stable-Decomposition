#pragma once
#include <optional>
#include <string>
#include <vector>
#include "pruning_options.hpp"
#include "epsilon.hpp"

struct ProgramOptions {
    double memory_limit_mb = 0;
    std::string input_file, output_file;
    std::optional<double> epsilon; // Legacy absolute diagonal input.
    std::optional<double> epsilon_percent;
    std::optional<std::vector<double>> epsilon_vector;
    bool help = false;
    bool no_output = false;
    bool hilbert = false;
    bool aida = false;
    std::string aida_output = "sccsum";
    bool old = false;
    bool compare = false;
    bool quick = false;
    bool profile = false;
    stable_decomposition::PruningOptions pruning_options;
    int image_size = 500;
};

ProgramOptions parse_arguments(int argc, char** argv, int parameters = 2);
std::string generate_output_path(const std::string& input, double epsilon);

std::string generate_output_path(const std::string& input, const stable_decomposition::Epsilon& epsilon);
std::string generate_output_path(const std::string& input, const std::vector<double>& epsilon);

template <std::size_t Dimension>
std::string generate_output_path(const std::string& input, const std::array<double, Dimension>& epsilon) {
    return generate_output_path(input, std::vector<double>(epsilon.begin(), epsilon.end()));
}
