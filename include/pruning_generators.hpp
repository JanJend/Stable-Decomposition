#pragma once

#include "progress.hpp"
#include <grlina/hom_generators.hpp>
#include <atomic>
#include <utility>
#include <unordered_map>
#include <vector>

namespace stable_decomposition {

using PruningCoefficients = graded_linalg::SparseMatrix<std::ptrdiff_t,
    graded_linalg::DefaultSparseStorage<std::ptrdiff_t>>;

// A cheap sufficient membership test for the growing K image sum over F_2.
// Equal supports at incomparable degrees must survive. Physical degrees also
// make the test valid when matrices use different coordinate grids.
template<class Matrix>
class PruningImageColumns {
    using Index = graded_linalg::matrix_index_t<Matrix>;
    using Column = std::vector<Index>;
    using Degree = typename Matrix::degree_type;
    struct Hash {
        std::size_t operator()(const Column& column) const {
            std::size_t hash = 0;
            for (auto row : column)
                hash ^= std::hash<Index>{}(row) + std::size_t(0x9e3779b9) + (hash << 6) + (hash >> 2);
            return hash;
        }
    };
    std::unordered_map<Column, std::vector<Degree>, Hash> seen_;
    bool insert(const Column& column, const Degree& degree) {
        auto& degrees = seen_[column];
        for (const auto& earlier : degrees)
            if (graded_linalg::Degree_traits<Degree>::smaller_equal(earlier, degree)) return false;
        degrees.erase(std::remove_if(degrees.begin(), degrees.end(), [&](const Degree& later) {
            return graded_linalg::Degree_traits<Degree>::smaller_equal(degree, later);
        }), degrees.end());
        degrees.push_back(degree);
        return true;
    }
public:
    void seed(const Matrix& matrix) {
        for (Index j = 0; j < matrix.get_num_cols(); ++j)
            if (!matrix.column(j).empty())
                insert(matrix.get_col(j), graded_linalg::geometric_degree(matrix, matrix.col_degrees[j]));
    }
    std::size_t append(const Matrix& image, Matrix& sum, PruningProfile* profile = nullptr) {
        std::size_t zeros = 0, duplicates = 0, retained = 0;
        for (Index j = 0; j < image.get_num_cols(); ++j) {
            if (image.column(j).empty()) { ++zeros; continue; }
            const auto column = image.get_col(j);
            const auto degree = graded_linalg::geometric_degree(image, image.col_degrees[j]);
            if (!insert(column, degree)) { ++duplicates; continue; }
            sum.append_column(column, degree);
            ++retained;
        }
        if (profile) {
            profile->k_image_columns += image.get_num_cols();
            profile->k_zero_columns += zeros;
            profile->k_duplicate_columns += duplicates;
            profile->k_retained_columns += retained;
        }
        return retained;
    }
};

// Store common modules once, rather than grades and empty columns for every map.
// A returned map owns its temporary lift; concurrent readers do not share caches.
template<class Matrix>
class PruningMapFamily {
    PruningCoefficients coefficients_;
    std::shared_ptr<const graded_linalg::Module<Matrix>> domain_, target_;
public:
    PruningMapFamily(PruningCoefficients coefficients,
                     std::shared_ptr<const graded_linalg::Module<Matrix>> domain,
                     std::shared_ptr<const graded_linalg::Module<Matrix>> target)
        : coefficients_(std::move(coefficients)), domain_(std::move(domain)), target_(std::move(target)) {
        if (!domain_ || !target_) throw std::invalid_argument("Map family requires common modules");
        const auto rows = target_->num_of_gens(), columns = domain_->num_of_gens();
        if (rows && std::size_t(columns) > std::size_t(std::numeric_limits<std::ptrdiff_t>::max() / rows))
            throw std::overflow_error("Flattened map coordinates exceed ptrdiff_t");
        if (!empty() && coefficients_.get_num_rows() != std::ptrdiff_t(rows) * columns)
            throw std::invalid_argument("Map family has incompatible coefficient coordinates");
    }
    std::size_t size() const { return coefficients_.get_num_cols(); }
    bool empty() const { return size() == 0; }
    graded_linalg::Homomorphism<Matrix> operator[](std::size_t index) const {
        auto lift = graded_linalg::empty_matrix_like(target_->presentation(), domain_->num_of_gens(), target_->num_of_gens());
        graded_linalg::set_geometric_degrees(lift,
            graded_linalg::geometric_row_degrees(domain_->presentation()),
            graded_linalg::geometric_row_degrees(target_->presentation()));
        const auto rows = target_->num_of_gens();
        for (auto entry : coefficients_.column(index)) lift.append_entry(entry / rows, entry % rows);
        return {domain_, target_, std::move(lift)};
    }
};

/** Find left and right E-module generators of Q = Hom_0(X,X(delta))/(eta E),
 * where E = End_0(X) and eta: X -> X(delta) is the canonical shift map.
 * End_d_0 first supplies representatives f_j of a vector-space basis of Q.
 * Composition gives the actions e * [f] = [e(delta) o f] and [f] * e = [f o e].
 * Nilpotent reduction first certifies elementary lowering factorizations,
 * then optionally samples lowering actions. Independently switched structured
 * and broad action searches retain sums and sample ordinary End_0 actions;
 * these searches do not require the nilpotent ideal. The shared certificate permits stopping
 * at any point; shared quotient coordinates are prepared only when needed.
 * Return coefficient columns for the left I and right K generating families;
 * their classes generate Q. profile only records dimensions
 * and family sizes and does not affect the algebra. With full_end_space,
 * use H itself and omit W; composition selection then generates H.
 */
template<class Matrix>
std::pair<PruningCoefficients, PruningCoefficients>
pruning_composition_coefficients(
    const graded_linalg::Homomorphism<Matrix>& eta,
    const typename Matrix::degree_type& delta,
    graded_linalg::HomAlgorithm hom_algorithm = graded_linalg::HomAlgorithm::optimised,
    PruningProfile* profile = nullptr, bool full_end_space = false,
    const graded_linalg::CompositionGeneratorOptions& generator_options = {},
    bool q_direct = true, int threads = 1) {
    auto source = eta.domain()->presentation();
    source.compute_rows_forward();
    const auto& target = eta.target()->presentation();
    if (threads < 1) throw std::invalid_argument("Thread count must be positive");
    const bool direct = !full_end_space && q_direct &&
        hom_algorithm == graded_linalg::HomAlgorithm::optimised;
    const int end_threads = std::max(1, threads / 2);
    auto solve_end = [&] {
        return measure(profile, &PruningProfile::end0, [&] {
            return graded_linalg::hom_space_coefficients(source, source, hom_algorithm, false, end_threads);
        });
    };
    // Both solves read the presentations. Composition is the first stage that
    // needs E; even the older quotient can compute its shifted Hom before E.
    auto pending = threads > 1 ? std::async(std::launch::async, solve_end)
        : std::future<PruningCoefficients>{};
    auto quotient = measure(profile, &PruningProfile::hom_quotient, [&] {
        const int workers = threads > 1 ? threads - end_threads : 1;
        return direct ? graded_linalg::End_d_0_coefficients(eta, hom_algorithm, workers)
            : graded_linalg::EndQuotientCoefficients<PruningCoefficients>{
                graded_linalg::hom_space_coefficients(source, target, hom_algorithm, false, workers),
                PruningCoefficients(0, std::ptrdiff_t(source.get_num_rows()) * target.get_num_rows())};
    });
    auto endomorphism_basis = pending.valid() ? pending.get() : solve_end();
    if (!direct && !full_end_space) {
        measure(profile, &PruningProfile::hom_quotient, [&] {
            quotient.subspace = endomorphism_basis;
            graded_linalg::MapCoefficientContext<Matrix>(source, target, threads).normalize(quotient.subspace, threads);
            graded_linalg::reduce_quotient_in_place(quotient.subspace, quotient.quotient, threads);
        });
    }
    auto selected = measure(profile, &PruningProfile::composition, [&] {
        return graded_linalg::budgeted_composition_generators<Matrix>(
            quotient.quotient, endomorphism_basis, quotient.subspace, source, target, generator_options,
            profile ? &profile->composition_statistics : nullptr, nullptr, threads);
    });
    if (profile) {
        profile->end_dimension = endomorphism_basis.get_num_cols();
        profile->shift_image_dimension = quotient.subspace.get_num_cols();
        profile->hom_dimension = quotient.quotient.get_num_cols() + quotient.subspace.get_num_cols();
        profile->original_maps = quotient.quotient.get_num_cols();
        profile->quotient_dimension = full_end_space ? 0 : quotient.quotient.get_num_cols();
        profile->i_maps = selected.first.get_num_cols();
        profile->k_maps = selected.second.get_num_cols();
    }
    return selected;
}

// Compatibility helper for callers that explicitly need materialized maps.
template<class Matrix>
std::pair<std::vector<graded_linalg::Homomorphism<Matrix>>,
          std::vector<graded_linalg::Homomorphism<Matrix>>>
pruning_composition_generators(
    const graded_linalg::Homomorphism<Matrix>& eta,
    const typename Matrix::degree_type& delta,
    graded_linalg::HomAlgorithm hom_algorithm = graded_linalg::HomAlgorithm::optimised,
    PruningProfile* profile = nullptr, bool full_end_space = false,
    const graded_linalg::CompositionGeneratorOptions& generator_options = {},
    bool q_direct = true, int threads = 1) {
    auto selected = pruning_composition_coefficients(eta, delta, hom_algorithm, profile,
        full_end_space, generator_options, q_direct, threads);
    return measure(profile, &PruningProfile::map_lifts, [&] { return std::make_pair(
        graded_linalg::homomorphisms_from_coefficients(selected.first, eta.domain(), eta.target()),
        graded_linalg::homomorphisms_from_coefficients(selected.second, eta.domain(), eta.target())); });
}

/** Compatibility wrapper: pull back to the current generators, then push
 * forward to the quotient by the fixed target submodule. The image-basis
 * selection and bounded batching are owned by Persistence-Algebra.
 */
template<class Matrix, class MapFamily>
std::vector<std::size_t> pruning_adaptive_restriction(
    const MapFamily& maps,
    const Matrix& source_generators, const Matrix& target_generators, int threads = 1,
    const std::atomic<int>* thread_budget = nullptr) {
    return graded_linalg::hom_image_basis_indices<Matrix>(maps, target_generators,
        &source_generators, nullptr, threads, thread_budget);
}

// In one fixed parent, equality of stored generators is a sufficient certificate.
// Different representatives conservatively invalidate the cached target.
template<class Matrix>
bool pruning_same_generators(const Matrix& a, const Matrix& b) {
    if (a.get_num_rows() != b.get_num_rows() || a.get_num_cols() != b.get_num_cols() ||
        graded_linalg::geometric_col_degrees(a) != graded_linalg::geometric_col_degrees(b)) return false;
    for (std::ptrdiff_t c = 0; c < a.get_num_cols(); ++c) {
        const auto& left = a.column(c);
        const auto& right = b.column(c);
        if (!std::equal(left.begin(), left.end(), right.begin(), right.end())) return false;
    }
    return true;
}

// Preserve the exact ambient generator basis: presentation minimization would
// also cancel rows and would therefore be wrong here.
template<class Matrix>
Matrix pruning_reduce_target(Matrix generators) {
    if constexpr (std::tuple_size<typename Matrix::degree_type>::value == 2) {
        Matrix payload = graded_linalg::empty_matrix_like(generators, generators.get_num_cols(), 0);
        payload.col_degrees = generators.col_degrees;
        return graded_linalg::bigraded_reduce(std::move(generators), std::move(payload), true, true).image;
    } else {
        Matrix free_presentation = graded_linalg::empty_matrix_like(generators, 0, generators.get_num_rows());
        free_presentation.row_degrees = generators.row_degrees;
        std::shared_ptr<const graded_linalg::Module<Matrix>> parent =
            std::make_shared<const graded_linalg::Module<Matrix>>(std::move(free_presentation));
        graded_linalg::Submodule<Matrix> image(parent, std::move(generators));
        image.minimize_generators(true, true);
        return image.generator_map().generator_lift();
    }
}

template<class Matrix>
Matrix pruning_preimage_with_target(const Matrix& map, const Matrix& target,
                                    bool projected) {
    Matrix empty = graded_linalg::empty_matrix_like(target, 0, target.get_num_rows());
    empty.row_degrees = target.row_degrees;
    return graded_linalg::inverse_image_generators(map, target, empty, projected, true);
}

} // namespace stable_decomposition
