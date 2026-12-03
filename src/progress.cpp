#include "progress.hpp"
#include "composition_options.hpp"
#include <iomanip>

namespace stable_decomposition {

void print_module_pruning_profile(std::ostream& out, const PruningProfile& profile,
                                  const PruningOptions& options) {
  const auto flags = out.flags();
  const auto precision = out.precision();
  out << "\nModule pruning options (0=off, 1=on):"
      << " thm32=" << int(options.thm32)
      << " proj_solve=" << int(options.proj_solve)
      << " i_pre_int=" << int(options.i_pre_int)
      << " q_direct=" << int(options.q_direct)
      << " nilpotent=" << int(options.composition_generators && options.composition_budget.certificates_enabled())
      << " e0_orbit=" << int(options.composition_generators && options.composition_budget.seeds_enabled())
      << " restrict_maps=" << int(options.restrict_maps)
      << " i_fast=" << int(options.i_fast)
      << " parallelise=" << int(options.threads > 1)
      << " i_target_reuse=" << int(options.i_target_reuse)
      << " k_batch=" << int(options.k_batch)
      << " k_filter=" << int(options.k_filter)
      << " i_reduce_batch=" << int(options.i_reduce_batch)
      << " threads=" << options.threads
      << " projected_preimages=" << int(options.proj_solve)
      << " full_end_space=" << int(!options.thm32)
      << " composition_generators=" << int(options.composition_generators)
      << " nilpotent_reduction=" << int(options.composition_generators && options.composition_budget.nilpotent_enabled())
      << " nilpotent_certificates=" << int(options.composition_generators && options.composition_budget.certificates_enabled())
      << " nilpotent_products=" << int(options.composition_generators && options.composition_budget.lowering_enabled())
      << " structured_action_generators=" << int(options.composition_generators && options.composition_budget.seeds_enabled())
      << " broad_action_generators=" << int(options.composition_generators && options.composition_budget.orbit_enabled())
      << " composition_certificates=" << int(options.composition_generators && options.composition_budget.certificates_enabled())
      << " composition_lowering=" << int(options.composition_generators && options.composition_budget.lowering_enabled())
      << " composition_seeds=" << int(options.composition_generators && options.composition_budget.seeds_enabled())
      << " complement_orbit_generators=" << int(options.composition_generators && options.composition_budget.orbit_enabled())
      << " amortize_reductions=" << int(options.k_batch)
      << " amortize_i_reductions=" << int(options.i_reduce_batch)
      << " hom_algorithm=" << graded_linalg::hom_algorithm_name(options.effective_hom_algorithm())
      << " parallel_hom_exactness=" << int(options.parallel_hom_exactness)
      << " adaptive_restriction=" << int(options.restrict_maps)
      << " reuse_target_reductions=" << int(options.i_target_reuse)
      << " single_solve_quotient=" << int(options.q_direct)
      << " update_i_target=" << int(options.i_fast)
      << " parallel_i=" << int(options.parallel_i_enabled())
      << " parallel_k=" << int(options.parallel_k_enabled())
      << " filter_k_images=" << int(options.k_filter)
      << " large_datasets=" << int(graded_linalg::large_dataset_reductions) << '\n'
      << "I iterations: " << profile.i_iterations << "; K iterations: " << profile.k_iterations << '\n'
      << (!options.thm32 ? "Initial full Hom basis: " : "Initial Hom quotient: ") << profile.original_maps
      << "; I maps: " << profile.i_maps << "; K maps: " << profile.k_maps << '\n';
  print_composition_options(out, options.composition_budget, options.composition_generators);
  if (options.composition_enabled()) for (std::size_t side = 0; side < 2; ++side) {
    const auto& stats = profile.composition_statistics[side];
    out << "Composition stages " << (side ? "K" : "I")
        << ": nilpotent-certificates=" << stats.elementary_certificates
        << " nilpotent-rank=" << stats.nilpotent_rank
        << " structured-attempts=" << stats.structured_attempts
        << " structured-retained=" << stats.e0_orbit
        << " structured-maps-saved=" << stats.nilpotent_generators - stats.structured_generators
        << " broad-attempts=" << stats.orbit_attempts
        << " broad-retained=" << stats.orbit_seeds << '\n';
  }
  out << "Maximum worker budgets: I " << profile.i_thread_budget_max
      << "; K " << profile.k_thread_budget_max << " (not simultaneous counts)\n";
  if (options.k_filter)
    out << "K image columns: " << profile.k_image_columns
        << "; zero: " << profile.k_zero_columns
        << "; graded duplicates: " << profile.k_duplicate_columns
        << "; retained: " << profile.k_retained_columns << '\n';
  if (options.composition_enabled())
    out << "Actual End dimension: " << profile.end_dimension
        << (!options.thm32 ? "; full Hom dimension: " : "; Hom/eta End dimension: ")
        << profile.original_maps << '\n';
  if (options.restrict_maps)
    out << "Adaptive restrictions retained (all passes): I " << profile.i_restriction_kept
        << '/' << profile.i_restriction_candidates << "; K " << profile.k_restriction_kept
        << '/' << profile.k_restriction_candidates << '\n';
  out << "K selection: " << options.k_selection << "; disabled after pass "
      << profile.k_selection_disabled_after_pass << " (0 = no automatic stop)\n";
  out
      << std::fixed << std::setprecision(6) << std::left << std::setw(26) << "Operation"
      << std::right << std::setw(10) << "Calls" << std::setw(14) << "Seconds" << '\n';
  auto row = [&](const char* label, const PruningTiming& timing) {
    out << std::left << std::setw(26) << label << std::right
        << std::setw(10) << timing.calls << std::setw(14) << timing.seconds << '\n';
  };
  row("Total", profile.total);
  row(!options.thm32 ? "End_d" : "End_d/0", profile.basis);
  row("  End_0", profile.end0); row("  Hom quotient", profile.hom_quotient);
  row("  Composition generators", profile.composition); row("Map family setup / lifts", profile.map_lifts);
  row("I active map lifts", profile.i_map_lifts); row("K active map lifts", profile.k_map_lifts);
  row("I phase", profile.i_phase); row("K phase", profile.k_phase);
  row("K image/sum group (wall)", profile.k_updates);
  row("I shift image", profile.i_shift);
  row("I target preparation", profile.i_target_prepare);
  row("I adaptive restriction", profile.i_adaptive_restriction); row("K adaptive restriction", profile.k_adaptive_restriction);
  row("I preimage", profile.i_preimage); row("I intersection", profile.i_intersection);
  row("I image / composition", profile.i_image); row("I generator reduction", profile.i_reduce);
  row("I cheap generator cleanup", profile.i_cleanup);
  row("I convergence check", profile.i_equal); row("K preimage", profile.k_preimage);
  row("K image / composition", profile.k_image); row("K sum", profile.k_sum);
  row("K generator reduction", profile.k_reduce);
  row("K worker sums", profile.k_merge);
  row("  I merge minimization", profile.i_merge_reduce);
  row("  K merge minimization", profile.k_merge_reduce);
  row("  K preimage minimization", profile.k_preimage_reduce);
  row("  K sum minimization", profile.k_sum_reduce);
  row("  K shift (in K image)", profile.k_shift);
  row("  K shift minimization", profile.k_shift_reduce);
  row("K convergence check", profile.k_equal); row("Quotient", profile.quotient);
  row("Presentation", profile.presentation); row("Minimization", profile.minimize);
  out << "Phase times include progress output. Operation times include internal minimization.\n";
  out.flags(flags);
  out.precision(precision);
}

void print_pruning_comparison(std::ostream& out, const PruningProfile& matrix, const PruningProfile& module) {
  const auto flags = out.flags();
  const auto precision = out.precision();
  out << std::defaultfloat << std::setprecision(3) << '\n'
      << std::left << std::setw(25) << "Operation" << std::right
      << std::setw(10) << "Old calls" << std::setw(10) << "New calls"
      << std::setw(11) << "Old s" << std::setw(11) << "New s"
      << std::setw(12) << "Old avg ms" << std::setw(12) << "New avg ms" << '\n';
  auto row = [&](const char* name, PruningTiming a, PruningTiming b, bool average = true) {
    out << std::left << std::setw(25) << name << std::right
        << std::setw(10) << a.calls << std::setw(10) << b.calls
        << std::setw(11) << a.seconds << std::setw(11) << b.seconds;
    for (const auto& t : {a, b}) {
      if (average && t.calls) out << std::setw(12) << 1000*t.seconds/t.calls;
      else out << std::setw(12) << "-";
    }
    out << '\n';
  };
  row("Total", matrix.total, module.total, false);
  row("I iterations", {static_cast<std::size_t>(matrix.i_iterations), matrix.i_phase.seconds},
                      {static_cast<std::size_t>(module.i_iterations), module.i_phase.seconds});
  row("K iterations", {static_cast<std::size_t>(matrix.k_iterations), matrix.k_phase.seconds},
                      {static_cast<std::size_t>(module.k_iterations), module.k_phase.seconds});
  row("End_d/0", matrix.basis, module.basis);
  row("I preimage", matrix.i_preimage, module.i_preimage);
  row("I intersection", matrix.i_intersection, module.i_intersection);
  row("I image / composition", matrix.i_image, module.i_image);
  row("I generator reduction", matrix.i_reduce, module.i_reduce);
  row("I convergence check", matrix.i_equal, module.i_equal);
  row("K preimage", matrix.k_preimage, module.k_preimage);
  row("K image / composition", matrix.k_image, module.k_image);
  row("K sum / append", matrix.k_sum, module.k_sum);
  row("K generator reduction", matrix.k_reduce, module.k_reduce);
  row("K convergence check", matrix.k_equal, module.k_equal);
  row("Quotient construction", matrix.quotient, module.quotient);
  row("Presentation", matrix.presentation, module.presentation);
  row("Minimization", matrix.minimize, module.minimize);
  out << "Module image/preimage/sum times include generator minimization.\n";
  out.flags(flags);
  out.precision(precision);
}

void print_progress(int iteration_I, size_t current, size_t total) {
  if(total != 0){
  int progress = (current * 100) / total;
  int bars = progress / 5; // 20 segments (100/5)

  std::cout << "\r Iteration " << iteration_I << " [";
  for (int i = 0; i < 20; ++i) {
    std::cout << (i < bars ? "█" : " ");
  }
  std::cout << "] " << progress << "%" << std::flush;
  }
}

} // namespace stable_decomposition
