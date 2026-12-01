#pragma once
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include "types.hpp"
#include <grlina/matrices/grid.hpp>

namespace stable_decomposition {
using Epsilon = graded_linalg::r2degree;

/** Validate every component and form the algorithm's shift 2 epsilon. */
template <typename Scalar, std::size_t Dimension>
std::array<Scalar, Dimension> pruning_shift(std::array<Scalar, Dimension> epsilon) {
    for (auto& component : epsilon) {
        const long double doubled = 2.0L * component;
        if (component < 0 || !std::isfinite(doubled) ||
            doubled > std::numeric_limits<Scalar>::max())
            throw std::invalid_argument("epsilon and 2*epsilon must be finite and nonnegative in every coordinate");
        component = static_cast<Scalar>(doubled);
    }
    return epsilon;
}
Epsilon pruning_shift(double epsilon);

template <typename Scalar, std::size_t Dimension>
std::string format_epsilon(const std::array<Scalar, Dimension>& epsilon, int precision = 6) {
    std::ostringstream out;
    out.precision(precision);
    out << '(';
    for (std::size_t i = 0; i < Dimension; ++i) out << (i ? "," : "") << epsilon[i];
    out << ')';
    return out.str();
}

/** Percentage of each bounding-box side across generator and relation degrees.
 * Empty presentations and zero-length sides produce zero components.
 */
template <typename Matrix>
auto epsilon_from_percent(const Matrix& matrix, double percent) -> typename Matrix::degree_type {
    if (!std::isfinite(percent) || percent < 0)
        throw std::invalid_argument("epsilon percentage must be finite and nonnegative");
    using Degree = typename Matrix::degree_type;
    Degree lower{}, upper{};
    bool first = true;
    for (const auto* degrees : {&matrix.row_degrees, &matrix.col_degrees}) {
        for (const auto& stored_degree : *degrees) {
            const auto degree = graded_linalg::geometric_degree(matrix, stored_degree);
            for (std::size_t axis = 0; axis < degree.size(); ++axis) {
                if (!std::isfinite(degree[axis]))
                    throw std::invalid_argument("Bounding-box coordinates must be finite");
                lower[axis] = first ? degree[axis] : std::min(lower[axis], degree[axis]);
                upper[axis] = first ? degree[axis] : std::max(upper[axis], degree[axis]);
            }
            first = false;
        }
    }
    Degree epsilon{};
    for (std::size_t axis = 0; axis < epsilon.size(); ++axis)
        epsilon[axis] = static_cast<typename Degree::value_type>(
            (static_cast<long double>(upper[axis]) - lower[axis]) * (percent / 100.0L));
    (void)pruning_shift(epsilon);
    return epsilon;
}

template <typename Matrix>
auto get_epsilon(std::optional<typename Matrix::degree_type> user_epsilon,
                 const Matrix& matrix, double percent = 1) -> typename Matrix::degree_type {
    const auto epsilon = user_epsilon ? *user_epsilon : epsilon_from_percent(matrix, percent);
    (void)pruning_shift(epsilon);
    std::cout << (user_epsilon ? "Using specified epsilon: " : "Using calculated epsilon: ")
              << format_epsilon(epsilon) << std::endl;
    return epsilon;
}

Epsilon epsilon_from_percent(const Mat& matrix, double percent);
std::optional<Epsilon> calculate_epsilon_from_matrix(const Mat& matrix);
/** Explicit coordinate vector, otherwise a percentage (default 1%). */
Epsilon get_epsilon(std::optional<Epsilon> user_epsilon, const Mat& matrix, double percent = 1);
} // namespace stable_decomposition
