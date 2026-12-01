#pragma once
#include <grlina/hom_generators.hpp>
#include <string>

namespace stable_decomposition {

// Named pruning steps default to on, except IFast and effective Parallelise.
// Hom uses Algorithm A-1/2 serially and Algorithm B with more than one worker.
// PivotIndex, KDeferReduce and ProgressThrottle are unconditional.
struct PruningOptions {
    bool proj_solve = true;
    bool i_pre_int = true; // Fuse the preimage and intersection on I's free generators.
    bool composition_generators = true; // Master switch for all composition stages.
    bool k_batch = true;
    bool k_filter = true; // Drop zero/graded-duplicate columns; batch by retained columns.
    graded_linalg::HomAlgorithm hom_algorithm = graded_linalg::HomAlgorithm::optimised;
    // threads > 1: replace hom_algorithm by B, whose local cokernels run in parallel.
    bool parallel_hom_exactness = true;
    bool restrict_maps = true; // Section 1.3: select independent restrictions at each pass start.
    std::string k_selection = "auto"; // auto | always | never; global adaptive switch still takes precedence.
    bool i_target_reuse = true;
    bool q_direct = true; // A-1/2: eliminate unshiftable pairs in one Hom solve.
    bool i_fast = false; // Fast I: refresh eta(I) before each map, rather than once per pass.
    bool i_reduce_batch = true; // Exact cleanup at 2x generator growth and group/pass end.
    graded_linalg::CompositionGeneratorOptions composition_budget;
    bool thm32 = true; // Use Q = End_(2 epsilon) / eta End_0.
    // Sole parallelism control: 1 is serial; >1 enables every compatible path.
    int threads = 1;
    bool parallel_i_enabled() const { return threads > 1 && !i_fast; }
    bool parallel_k_enabled() const { return threads > 1; }
    graded_linalg::HomAlgorithm effective_hom_algorithm() const {
        return threads > 1 && parallel_hom_exactness ? graded_linalg::HomAlgorithm::hom_exactness : hom_algorithm;
    }
    bool composition_enabled() const {
        return composition_generators && composition_budget.enabled();
    }
};

} // namespace stable_decomposition
