// Compact storage is converted at the pruning boundary, never edited inside.
#define GRLINA_CSC_COMPILE_WARNINGS 0
#define GRLINA_CSC_RUNTIME_WARNINGS 1
#include <grlina/matrices/grid.hpp>
#include "pruning.hpp"
#include <cassert>
#include <sstream>

using namespace graded_linalg;
namespace sd = stable_decomposition;

template<class Matrix>
void check_parameter_storage() {
    using Degree = typename Matrix::degree_type;
    using Index = matrix_index_t<Matrix>;
    constexpr auto dimension = std::tuple_size<Degree>::value;
    Degree early{}, late{};
    early.fill(0.25); late.fill(1.25);
    Matrix matrix(0, 2, {}, {early, late});
    // Relations on every axis exercise genuine higher-dimensional kernels.
    for (std::size_t axis = 0; axis < dimension; ++axis) {
        auto degree = late;
        degree[axis] += 4 + axis;
        matrix.append_column(vec<Index>{0}, degree);
        matrix.append_column(vec<Index>{1}, degree);
    }
    if constexpr (matrix_grid_backed_v<Matrix>) {
        auto unused = late;
        unused.fill(100);
        matrix.include_real_degrees({unused});
    }
    Module<Matrix> source(matrix);
    source.compute_projective_resolution();
    source.inj_res_ = ChainComplex<Matrix>(vec<Matrix>{matrix});
    auto compact = sd::convert_module_storage<CSCStorage<Index>>(source);
    auto round_trip = sd::convert_module_storage<matrix_storage_t<Matrix>>(compact);
    static_assert(std::is_same_v<decltype(round_trip), Module<Matrix>>);
    assert(compact.res_complete_ == source.res_complete_);
    assert(compact.proj_res_.size() == source.proj_res_.size());
    assert(compact.inj_res_.size() == source.inj_res_.size());
    for (std::size_t i = 0; i < source.proj_res_.size(); ++i) {
        const auto& before = source.proj_res_[i];
        const auto& after = round_trip.proj_res_[i];
        assert(before.col_degrees == after.col_degrees && before.row_degrees == after.row_degrees);
        for (Index j = 0; j < before.get_num_cols(); ++j) assert(before.get_col(j) == after.get_col(j));
        if constexpr (matrix_grid_backed_v<Matrix>) assert(before.grid_ == after.grid_);
    }
    sd::PruningOptions options;
    options.threads = 1;
    sd::PruningProfile profile;
    const auto expected = sd::pruning(source, 0.5, false, &profile, options);
    assert(profile.quotient_dimension > 0 && profile.i_iterations > 0 && profile.k_iterations > 0);
    using PackedModule = decltype(compact);
    auto parent = std::make_shared<const PackedModule>(compact);
    std::ostringstream warnings;
    auto* old_buffer = std::cerr.rdbuf(warnings.rdbuf());
    const auto actual = sd::pruning(compact, 0.5, false, nullptr, options);
    const auto pair = sd::pruning_pair(*parent, 0.5, false, nullptr, options);
    std::cerr.rdbuf(old_buffer);
    assert(warnings.str().find("CSC performance warning") == std::string::npos);
    assert(pair.first.parent().get() == parent.get() && pair.second.parent().get() == parent.get());
    assert(actual.presentation().is_graded_matrix());
    assert(geometric_row_degrees(actual.presentation()) == geometric_row_degrees(expected.presentation()));
    assert(geometric_col_degrees(actual.presentation()) == geometric_col_degrees(expected.presentation()));
    for (double value : {0.0, 1.5, 1.75, 3.0, 6.0}) {
        Degree point{};
        point.fill(value);
        assert(actual.dimension_at(point) == expected.dimension_at(point));
    }
}

int main() {
    check_parameter_storage<CoordGradedSparseMatrix<double, 3, int>>();
    check_parameter_storage<GridGradedSparseMatrix<long double, 3, long>>();
    check_parameter_storage<CoordGradedSparseMatrix<float, 4, long>>();
    check_parameter_storage<GridGradedSparseMatrix<double, 4, int>>();
    using Editable = R2GradedSparseMatrix<int>;
    using Compact = R2GradedSparseMatrix<int, CSCStorage<int>>;
    Editable matrix(sd::Mat(2, 1, {{0}, {0}}, {{0.25, 1.5}, {1.25, -2}}, {{0.25, -2}}));
    Module<Editable> source(matrix);
    source.compute_projective_resolution();
    assert(source.proj_res_.size() > 1);
    source.inj_res_ = ChainComplex<Editable>(vec<Editable>{matrix});
    const auto expected = sd::pruning(source, 0.5);
    auto compact = sd::convert_module_storage<CSCStorage<int>>(source);
    assert(compact.res_complete_);
    assert(compact.proj_res_.size() == source.proj_res_.size());
    assert(!compact.inj_res_.empty());
    assert(compact.inj_res_.size() == source.inj_res_.size());
    assert(compact.presentation().row_degrees == source.presentation().row_degrees);
    auto parent = std::make_shared<const Module<Compact>>(compact);
    auto original = parent.get();
    std::weak_ptr<const Module<Compact>> lifetime = parent;
    const auto before = compact.presentation().data;
    std::ostringstream warnings;
    auto* old_buffer = std::cerr.rdbuf(warnings.rdbuf());
    auto actual = sd::pruning(compact, 0.5);
    auto pair = sd::pruning_pair(*parent, 0.5);
    std::cerr.rdbuf(old_buffer);
    assert(warnings.str().find("CSC performance warning") == std::string::npos);
    assert(actual.presentation().row_degrees == expected.presentation().row_degrees);
    assert(actual.presentation().col_degrees == expected.presentation().col_degrees);
    assert(compact.presentation().data.shares_storage_with(before));
    assert(pair.first.parent().get() == original && pair.second.parent().get() == original);
    assert(pair.first.generator_map().generator_lift().is_graded_matrix());
    assert(pair.second.generator_map().generator_lift().is_graded_matrix());
    parent.reset();
    assert(!lifetime.expired());
    assert(!pair.first.generator_map().generator_lift().get_col(0).empty());
    // This shift kills the generator: empty Q gives K=ker(eta)=M.
    assert(pair.second.equals(pair.first));

    const long double precise = 1.234567890123456789L;
    using Precise = GridGradedSparseMatrix<long double, 2, long>;
    Precise precision(0, 1, {}, {{precise, -precise}});
    auto precision_result = sd::pruning(Module<Precise>(precision), 0);
    assert(precision_result.presentation().real_row_degree(0)[0] == precise);
    assert(precision_result.presentation().grid_ == precision.grid_);
}
