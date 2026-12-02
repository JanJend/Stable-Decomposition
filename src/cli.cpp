#define STB_IMAGE_WRITE_IMPLEMENTATION
#include <grlina/invariants/hilbert_function.hpp>
#include "cli.hpp"
#include "pruning.hpp"
#include <grlina/invariants/hilbert_plot.hpp>
#include <grlina/isomorphism_test.hpp>
#ifdef PRUNING_WITH_AIDA
#include <aida_interface.hpp>
#endif
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <grlina/matrices/matrix_algorithms.hpp>

namespace stable_decomposition {
namespace fs = std::filesystem;
namespace {

std::ofstream output_file(const fs::path& path) {
    if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write " + path.string());
    out.exceptions(std::ios::badbit | std::ios::failbit);
    return out;
}

} // namespace

void write_module(const Module& module, const fs::path& path) {
    auto out = output_file(path);
    module.to_stream(out);
}


void write_hilbert_images(Module& input, Module& output, const fs::path& prefix, int size) {
    auto degrees = support_degrees(input);
    const auto output_degrees = support_degrees(output);
    degrees.insert(degrees.end(), output_degrees.begin(), output_degrees.end());
    if (degrees.empty()) degrees.push_back({0,0});
    double xmin=degrees[0][0], xmax=xmin, ymin=degrees[0][1], ymax=ymin;
    for (const auto& d : degrees) {
        xmin=std::min(xmin,d[0]); xmax=std::max(xmax,d[0]);
        ymin=std::min(ymin,d[1]); ymax=std::max(ymax,d[1]);
    }
    const double dx = xmax > xmin ? (xmax-xmin)*0.05 : 0.1;
    const double dy = ymax > ymin ? (ymax-ymin)*0.05 : 0.1;
    xmin-=dx; xmax+=dx; ymin-=dy; ymax+=dy;
    vec<double> xs(size), ys(size);
    for (int i=0; i<size; ++i) {
        xs[i]=xmin+(xmax-xmin)*i/(size-1);
        ys[i]=ymin+(ymax-ymin)*i/(size-1);
    }
    std::cout << "Computing Hilbert images on a shared " << size << " x " << size << " grid...\n";
    // Explicitly complete the resolutions: counting presentation degrees alone
    // would omit syzygies and can give incorrect dimensions.
    input.compute_projective_resolution();
    output.compute_projective_resolution();
    const auto before = input.hilbert_function();
    const auto after = output.hilbert_function();
    int positive_min=std::numeric_limits<int>::max(), positive_max=0;
    for (const auto* grid : {&before,&after}) for (const auto& row : grid->values) for (int value : row)
        if (value > 0) { positive_min=std::min(positive_min,value); positive_max=std::max(positive_max,value); }
    if (positive_max == 0) positive_min=1;
    const auto before_path=prefix.string()+"_input_hilbert.png";
    const auto after_path=prefix.string()+"_output_hilbert.png";
    graded_linalg::save_png(graded_linalg::hilbert_function_image(before, xs, ys, size, size,
        positive_min, positive_max, "Input Hilbert function"), before_path);
    graded_linalg::save_png(graded_linalg::hilbert_function_image(after, xs, ys, size, size,
        positive_min, positive_max, "Output Hilbert function"), after_path);
    std::cout << "Saved Hilbert images: " << before_path << "\n                      " << after_path << '\n';
}

#ifdef PRUNING_WITH_AIDA
namespace {
struct Decomposition {
    std::size_t summands = 0;
    std::map<std::string,int> types, signatures;
};

enum class DecompositionFiles { none, sccsum, block_diagonal };

// Decomposes in place and builds one summand at a time, so no summand keeps a copy of
// the presentation's grid. sccsum writes <stem>.sccsum; block_diagonal writes AIDA's -d
// files <stem>_block_diagonal.scc and <stem>_block_diagonal.summands. AIDA's output does
// not depend on threads.
template<class Matrix>
Decomposition decompose(const graded_linalg::Module<Matrix>& module,
                        DecompositionFiles files = DecompositionFiles::none, const std::string& stem = {},
                        int threads = 1) {
    using Degree = typename Matrix::degree_type;
    using Index = graded_linalg::matrix_index_t<Matrix>;
    using AidaMatrix = graded_linalg::GridGradedSparseMatrix<typename Degree::value_type,
        std::tuple_size<Degree>::value, Index>;
    using AidaModule = graded_linalg::Module<AidaMatrix>;
    using Decomposer = aida::AIDA_functor<Index>;
    Decomposition result;
    AidaModule working{AidaMatrix(module.presentation())};
    working.minimize(); // AIDA requires a minimal presentation.
    std::vector<aida::Summand_indices_t<Index>> summands;
    if (working.num_of_gens() != 0) {
        working.sort_compatibly();
        Decomposer decomposer;
        decomposer.config.sort = true;
        decomposer.config.threads = threads;
        decomposer(working, summands);
    }
    const AidaMatrix& matrix = working.presentation();
    result.summands = summands.size();
    std::ofstream file;
    if (files == DecompositionFiles::sccsum) {
        file = output_file(stem + ".sccsum");
        file << "scc2020sum\n" << summands.size() << '\n';
    } else if (files == DecompositionFiles::block_diagonal) {
        auto matrix_file = output_file(stem + "_block_diagonal.scc");
        matrix.to_stream(matrix_file);
        auto summand_file = output_file(stem + "_block_diagonal.summands");
        summand_file << "aida_summands\n1\n";
        Decomposer::summands_to_stream(summands, summand_file);
    }
    std::vector<Index> row_position(matrix.get_num_rows(), -1);
    for (const auto& indices : summands) {
        const std::string type = aida::block_type_name(indices.type);
        ++result.types[type];
        auto presentation = Decomposer::summand_matrix(matrix, indices, row_position);
        if (files == DecompositionFiles::sccsum) {
            file << '\n' << type << '\n';
            presentation.to_stream(file);
        }
        AidaModule summand(std::move(presentation));
        summand.minimize();
        // Compare graded Betti signatures, not coefficient matrices or presumed
        // isomorphism classes. Minimal presentations can have different bases.
        std::ostringstream key;
        key << std::setprecision(17);
        for (auto sorted : {summand.presentation().real_row_degrees(), summand.presentation().real_col_degrees()}) {
            std::sort(sorted.begin(),sorted.end(),graded_linalg::Degree_traits<Degree>::lex_lambda());
            key << '[';
            for (const auto& d : sorted) key << format_epsilon(d, 17);
            key << ']';
        }
        ++result.signatures[key.str()];
    }
    return result;
}

} // namespace

void compare_decompositions(const CliModule& input, const CliModule& output, const fs::path& prefix,
                            bool block_diagonal, int threads) {
    const auto files = block_diagonal ? DecompositionFiles::block_diagonal : DecompositionFiles::sccsum;
    const auto before_stem=prefix.string()+"_input_decomposition";
    const auto after_stem=prefix.string()+"_output_decomposition";
    auto saved = [&](const std::string& stem) {
        return block_diagonal ? stem + "_block_diagonal.scc and " + stem + "_block_diagonal.summands"
                              : stem + ".sccsum";
    };
    std::cout << "Running AIDA on the input module...\n" << std::flush;
    auto before=decompose(input,files,before_stem,threads);
    std::cout << "Running AIDA on the pruned module...\n" << std::flush;
    auto after=decompose(output,files,after_stem,threads);
    int shared=0;
    for (const auto& entry : before.signatures) {
        auto found=after.signatures.find(entry.first);
        if (found != after.signatures.end()) shared+=std::min(entry.second,found->second);
    }
    std::ostringstream summary;
    summary << "AIDA decomposition comparison\n"
            << "Summands: input=" << before.summands << ", output=" << after.summands << '\n'
            << "Type            Input    Output\n";
    for (const std::string type : {"free","cyclic","interval","non-interval"})
        summary << std::left << std::setw(16) << type << std::setw(9) << before.types[type] << after.types[type] << '\n';
    summary << "Summands with matching graded Betti signatures: " << shared << '\n'
            << "Compared at their actual grades, including pruning's final shift.\n"
            << "Matching signatures do not prove isomorphism. Different decompositions are expected after pruning.\n";
    const auto report_path=prefix.string()+"_decomposition_comparison.txt";
    auto report=output_file(report_path);
    report << summary.str() << "\nSignature multiplicities (generator degrees then relation degrees)\n"
           << "Input  Output  Signature\n";
    auto signatures=before.signatures;
    signatures.insert(after.signatures.begin(),after.signatures.end());
    for (const auto& entry : signatures)
        report << before.signatures[entry.first] << "      " << after.signatures[entry.first] << "       " << entry.first << '\n';
    std::cout << summary.str() << "Saved decompositions: " << saved(before_stem) << "\n                      " << saved(after_stem)
              << "\nSaved comparison: " << report_path << '\n';
}
#endif

Module compare_pruning(const Module& input, const Epsilon& epsilon, const fs::path& prefix) {
    // Prepare independent copies of the same presentation before timing either run.
    Mat old_input = input.presentation();
    Module new_input(input.presentation());
    PruningProfile old_profile, new_profile;
    std::cout << "Running matrix pruning...\n" << std::flush;
    Module old_output(pruning_profiled(old_input, epsilon, false, &old_profile));
    std::cout << "Running module pruning...\n" << std::flush;
    Module new_output = pruning(std::move(new_input), epsilon, false, &new_profile);

    std::ostringstream report;
    print_pruning_comparison(report, old_profile, new_profile);
    // Normalize copies with the same minimizer; all checks are outside pruning timers.
    Module old_checked(old_output.presentation()), new_checked(new_output.presentation());
    old_checked.minimize();
    new_checked.minimize();
    const auto& old_p = old_checked.presentation();
    const auto& new_p = new_checked.presentation();
    auto compare_degrees = [&](const char* label, const auto& a, const auto& b) {
        std::map<graded_linalg::r2degree, std::pair<std::size_t, std::size_t>> counts;
        for (const auto& d : a) ++counts[d].first;
        for (const auto& d : b) ++counts[d].second;
        const bool same = std::all_of(counts.begin(), counts.end(), [](const auto& entry) {
            return entry.second.first == entry.second.second;
        });
        report << label << " degrees: " << (same ? "match" : "DIFFER") << '\n';
        for (const auto& entry : counts) if (entry.second.first != entry.second.second)
            report << std::setprecision(17) << "  (" << entry.first[0] << ", " << entry.first[1]
                   << "): matrix=" << entry.second.first << ", module=" << entry.second.second << '\n';
        return same;
    };
    bool match = compare_degrees("Generator", old_p.row_degrees, new_p.row_degrees);
    match = compare_degrees("Relation", old_p.col_degrees, new_p.col_degrees) && match;
    const bool degrees_match = match;
#ifdef PRUNING_WITH_AIDA
    std::cout << "Running AIDA on both pruning results...\n" << std::flush;
    const auto old_decomposition = decompose(old_checked);
    const auto new_decomposition = decompose(new_checked);
    const bool counts_match = old_decomposition.summands == new_decomposition.summands;
    const bool types_match = old_decomposition.types == new_decomposition.types;
    const bool signatures_match = old_decomposition.signatures == new_decomposition.signatures;
    if (counts_match && types_match && signatures_match) {
        report << "AIDA: match; " << old_decomposition.summands << " indecomposables (";
        const char* separator = "";
        for (const auto& entry : old_decomposition.types) {
            report << separator << entry.second << ' ' << entry.first;
            separator = ", ";
        }
        report << "); degree signatures match.\n";
    } else {
        report << "AIDA: DIFFER; indecomposables matrix=" << old_decomposition.summands
               << ", module=" << new_decomposition.summands << '\n';
        auto types = old_decomposition.types;
        types.insert(new_decomposition.types.begin(), new_decomposition.types.end());
        for (const auto& entry : types) {
            auto count = [&](const auto& decomposition) {
                auto found = decomposition.types.find(entry.first);
                return found == decomposition.types.end() ? 0 : found->second;
            };
            if (count(old_decomposition) != count(new_decomposition))
                report << "  " << entry.first << ": matrix=" << count(old_decomposition)
                       << ", module=" << count(new_decomposition) << '\n';
        }
        report << "  Degree signatures: " << (signatures_match ? "match" : "DIFFER") << '\n';
    }
    match = match && counts_match && types_match && signatures_match;
#else
    report << "AIDA: unavailable.\n";
#endif
    auto multiplicity = [](const auto& degrees) {
        std::map<graded_linalg::r2degree, std::size_t> counts;
        std::size_t largest = 0;
        for (const auto& d : degrees) largest = std::max(largest, ++counts[d]);
        return largest;
    };
    const auto k = std::max(multiplicity(old_p.row_degrees), multiplicity(new_p.row_degrees));
    // Benchmarked up to k=4; larger blocks can require exponential enumeration.
    constexpr std::size_t exact_multiplicity_limit = 4;
    if (!degrees_match || k <= exact_multiplicity_limit) {
        const bool isomorphic = graded_linalg::is_isomorphic(old_p, new_p, true);
        report << "Isomorphism: " << (isomorphic ? "match" : "DIFFER") << ".\n";
        match = match && isomorphic;
    } else {
        report << "Isomorphism: skipped (generator multiplicity " << k << " > "
               << exact_multiplicity_limit << ").\n";
    }
    report << (match ? "Checks passed.\n" : "Checks FAILED.\n");
    const fs::path path = prefix.string() + "_pruning_comparison.txt";
    auto file = output_file(path);
    file << report.str();
    std::cout << report.str() << "Output directory: " << fs::absolute(path).parent_path().string()
              << "\nSaved comparison: " << path.filename().string() << '\n';
    return new_output;
}

} // namespace stable_decomposition
