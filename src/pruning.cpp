

/**
 * @file pruning.cpp
 * @brief
 * @version 0.3.0
 * @date 2025-10-6
 *
 * @copyright
 *
 */

#include "pruning.hpp"
#include <grlina/module/submodule.hpp>
#include <grlina/hom_interface.hpp>
#include <numeric>
#include <algorithm>
#include <random>
#include <stdexcept>
#include <grlina/matrices/matrix_algorithms.hpp>


namespace stable_decomposition {

using namespace graded_linalg;

graded_linalg::r2degree pruning_shift(double epsilon) {
    return pruning_shift(Epsilon{epsilon, epsilon});
}

// Preserve the existing compiled R2 entry points.
std::pair<Submodule, Submodule> pruning_pair(const Module& X, const Epsilon& epsilon, bool quick,
                                         PruningProfile* profile, const PruningOptions& options) {
  return stable_decomposition::pruning_pair<Mat>(X, epsilon, quick, profile, options);
}

Module pruning(Module X, const Epsilon& epsilon, bool quick, PruningProfile* profile, const PruningOptions& options) {
  return stable_decomposition::pruning<Mat>(std::move(X), epsilon, quick, profile, options);
}

std::pair<Mat, Mat> pruning_pair(Mat &M, const Epsilon& epsilon, const bool quick) {
  // In this function, matrices either represent presentations of modules (relations -> generators),
  // or generators of a submodule (generators of submodule -> generators of module).
  // Therefore, matrices representing submodules only make sense w.r.t. an ambient module,
  // while a presentation of a module exists independently.
  // If quick==false, the number of iterations gives an upper bound on d_I(M,Pru_M).
  // If quick==true, we run a different version that often gives fewer iterations, but with no such bound

  const auto shift = pruning_shift(epsilon);
  Mat shifted_module = M;                                      // presentation matrix for M(2ε)
  shifted_module.shift(shift);
  auto B = timed_with_progress("End_d/0", [&] {
    return graded_linalg::End_d_0(M, shift, true);
  });

  /////////////////////////////////////////////////////////////////////
  ////////// Build the module I from the pruning pair (I,K) //////////
  /////////////////////////////////////////////////////////////////////
  auto parent = std::make_shared<const Module>(M);
  // No additional constraints: I=M and K=ker(eta), also in quick mode.
  if (B.empty()) {
    auto eta = Homomorphism<Mat>::canonical_shift(parent, shift);
    return {graded_linalg::all_submodule(M), eta.kernel().generator_map().generator_lift()};
  }
  Mat I = graded_linalg::all_submodule(M);                         // generators of Iᵢ ⊆ M, initialized I₀ = M ⊆ M
  int iteration_I = 1;
  std::vector<size_t> B_indices(B.size());
  B_indices.resize(B.size());                       // Gives the order we iterate over B. Randomized
  std::iota(B_indices.begin(), B_indices.end(), 0); // if quick==true
  if(quick){
    std::random_device rd;
    std::mt19937 g(rd());
    std::shuffle(B_indices.begin(), B_indices.end(), g);
    std::cout << std::endl;
  }
  size_t one_fifth = B.size();
  if(B.size() >= 20){
    one_fifth = B.size()/5;
  }
  Mat last_changed_I_new = I;
  size_t last_changed_iteration = B.size() - 1;
  bool done = false;
  Mat I_new = I;                                  // Iᵢ₊₁ = ⋂_f f⁻¹(sh(Iᵢ, 2ε)),
  for (;;) {
    assert(I.row_degrees == M.row_degrees);
    size_t idx = 0;
    Mat canI;
    if(!quick){
      canI = I_new;                               // generators of can(Iᵢ) ⊆ M(2ε)
      // Keep source degrees; the ambient row degrees are shifted to M(2 epsilon).
      canI.shift_generators(shift);
      canI = graded_linalg::reduce_submodule(shifted_module, canI);
    }
    for (size_t counter = 0; counter < B.size(); counter++) {
      print_progress(iteration_I, ++idx, B.size());
      Mat& f = B[B_indices[counter]];
      Mat foI = f * I_new;                          // generators of f(Iᵢ) ⊆ M(2ε)
      if(quick){
        canI = I_new;                               // generators of can(Iᵢ) ⊆ M(2ε)
        // Keep source degrees; the ambient row degrees are shifted to M(2 epsilon).
        canI.shift_generators(shift);
        canI = graded_linalg::reduce_submodule(shifted_module, canI);
      }
      Mat inv = foI.inverse_image(shifted_module, canI); // generators of f⁻¹(can(Iᵢ)) ⊆ I
      Mat I_newxinv = I_new * inv;
      I_new = graded_linalg::reduce_submodule(M, I_newxinv);     // generators of f⁻¹(can(Iᵢ)) ⊆ M
      // The preimage kernel and its image in M may have redundant generators.
      // Break if we have gone one full run through all f without any change.
      // Quick mode checks for stagnation periodically within the pass.
      if(quick && (B.size() - 1 - counter) % one_fifth == 0){
        if(!Submodule(parent, I_new).contains(Submodule(parent, last_changed_I_new))){
          last_changed_I_new = I_new;
          last_changed_iteration = counter;
          continue;
        }
        if(last_changed_iteration == counter){
          done = true;
          I = I_new;
          break;
        }
      }
    }

    print_progress(iteration_I, idx, B.size());
    std::cout << std::endl;
    if(quick){
      if(done){
        break;
      }
      iteration_I++;
      continue;
    }
    if(Submodule(parent, I_new).contains(Submodule(parent, I))){
      break;
    }
    I = I_new;
    iteration_I++;
  }

  /////////////////////////////////////////////////////////////////////
  ////////// Build the module K from the pruning pair (I,K) //////////
  /////////////////////////////////////////////////////////////////////
  done = false;
  Mat canI = I;                                    // generators of can(I) ⊆ M(2ε)
  canI.shift_generators(shift);
  Mat K = graded_linalg::zero_submodule(M);                        // generators of Kᵢ ⊆ M, initialized K₀ = 0 ⊆ M
  Mat K_new = K;
  int iteration_K = 1;
  Mat last_changed_K_new = K;
  last_changed_iteration = B.size() - 1;
  for (;;) {
    size_t idx = 0;
    assert(K.row_degrees == M.row_degrees);
    // Ordinary passes use the fixed K; quick mode uses the accumulated K_new.
    if(!quick){
      Mat K_new = graded_linalg::zero_submodule(M);                  // Kᵢ₊₁ = ∑_f sh⁻¹(f(Kᵢ), 2ε)
    }
    for (size_t counter = 0; counter < B.size(); counter++) {
      print_progress(iteration_K, ++idx, B.size());
      Mat& f = B[B_indices[counter]];
      Mat S;
      if(quick){
        S = f * K_new;
      }else{
        S = f * K;                                    // generators of f(Kᵢ) ⊆ M(2ε)
      }
      canI = I;                                    // generators of can(I) ⊆ M(2ε)
      canI.shift_generators(shift);
      S = canI.inverse_image(shifted_module, S);          // generators of sh⁻¹(f(Kᵢ), 2ε) ⊆ I
      // inverse_image mutates its receiver, so canI is rebuilt for each map.
      S = I * S;                                    // generators of sh⁻¹(f(Kᵢ), 2ε) ⊆ M
      K_new.append_matrix(S);                       // Accumulate the preimage generators.
      K_new = graded_linalg::reduce_submodule(M, K_new);
      // Break if we have gone one full run through all f without any change.
      // Quick mode checks for stagnation periodically within the pass.
      if(quick && (B.size() - 1 - counter) % one_fifth == 0){
        if(!Submodule(parent, last_changed_K_new).contains(Submodule(parent, K_new))){
          last_changed_K_new = K_new;
          last_changed_iteration = counter;
          continue;
        }
        if(last_changed_iteration == counter){
          done = true;
          K = K_new;
          break;
        }
      }
    }
    K_new = graded_linalg::reduce_submodule(M, K_new);
    print_progress(iteration_K, idx, B.size());
    std::cout << std::endl;
    if(quick){
      if(done){
        break;
      }
      iteration_K++;
      continue;
    }
    if(Submodule(parent, K).contains(Submodule(parent, K_new)))
      break;
    std::swap(K, K_new);
    iteration_K++;
  }
  std::cout << iteration_I << " iterations for I, " << iteration_K << " iterations for K" << std::endl;
  return {I, K};
}

Mat pruning(Mat &M, const Epsilon& epsilon, bool quick) {
  auto [I, K] = pruning_pair(M, epsilon, quick);         // generators for I ⊆ M and K ⊆ M
  M.append_matrix(K);                           // presentation for M / K
  Mat Pru_M = I.presentation_of_submodule(M);   // presentation for I / K
  Pru_M.sort_compatibly();
  Pru_M.column_reduction_graded_w_deletion();
  Pru_M.minimize();
  Pru_M.shift({-epsilon[0], -epsilon[1]});
  return Pru_M;
}






} // namespace stable_decomposition

namespace stable_decomposition {
std::pair<Submodule, Submodule> pruning_pair(const Module& X, double epsilon, bool quick,
        PruningProfile* profile, const PruningOptions& options) {
    return pruning_pair(X, Epsilon{epsilon, epsilon}, quick, profile, options);
}
Module pruning(Module X, double epsilon, bool quick, PruningProfile* profile, const PruningOptions& options) {
    return pruning(std::move(X), Epsilon{epsilon, epsilon}, quick, profile, options);
}
std::pair<Mat, Mat> pruning_pair(Mat& M, double epsilon, bool quick) {
    return pruning_pair(M, Epsilon{epsilon, epsilon}, quick);
}
Mat pruning(Mat& M, double epsilon, bool quick) {
    return pruning(M, Epsilon{epsilon, epsilon}, quick);
}
} // namespace stable_decomposition
