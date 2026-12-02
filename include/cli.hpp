#pragma once
#include "epsilon.hpp"
#include <filesystem>

#ifndef PRUNING_PARAMETER_COUNT
#define PRUNING_PARAMETER_COUNT 2
#endif

namespace stable_decomposition {
using CliMatrix = std::conditional_t<PRUNING_PARAMETER_COUNT == 2, Mat,
    graded_linalg::CoordGradedSparseMatrix<double, PRUNING_PARAMETER_COUNT, index_t>>;
using CliModule = graded_linalg::Module<CliMatrix>;
void write_module(const Module& module, const std::filesystem::path& path);
Module compare_pruning(const Module& input, const Epsilon& epsilon, const std::filesystem::path& prefix);
void write_hilbert_images(Module& input, Module& output, const std::filesystem::path& prefix, int size);
#ifdef PRUNING_WITH_AIDA
void compare_decompositions(const CliModule& input, const CliModule& output, const std::filesystem::path& prefix,
                            bool block_diagonal = false, int threads = 1);
#endif
}
