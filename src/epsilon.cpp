#include "epsilon.hpp"
#include "delta.hpp"
#include <algorithm>
#include <iostream>

namespace stable_decomposition {

Epsilon epsilon_from_percent(const Mat& matrix, double percent) {
    return epsilon_from_percent<Mat>(matrix, percent);
}

std::optional<Epsilon> calculate_epsilon_from_matrix(const Mat& matrix) {
    if (matrix.row_degrees.empty() && matrix.col_degrees.empty()) return std::nullopt;
    return epsilon_from_percent(matrix, 1);
}

Epsilon get_epsilon(std::optional<Epsilon> user_epsilon, const Mat& matrix, double percent) {
    return get_epsilon<Mat>(user_epsilon, matrix, percent);
}

// Historical function names retained as aliases.
std::optional<Epsilon> calculate_delta_from_matrix(const Mat& matrix) {
    return calculate_epsilon_from_matrix(matrix);
}
Epsilon get_delta(std::optional<Epsilon> value, const Mat& matrix) {
    return get_epsilon(value, matrix);
}
} // namespace stable_decomposition
