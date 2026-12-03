# Algebra extraction and source layout

## Layout

`main.cpp` is the command-line entry point. Compiled implementations live in
`src/`, with declarations and template implementations in `include/`.

- `include/module_pruning.hpp`: module-based pruning and I/K iterations.
- `src/pruning.cpp`: compiled two-parameter entry points and the original matrix implementation.
- `src/epsilon.cpp` / `include/epsilon.hpp`: the parameter-selection heuristic.
- `src/utils.cpp` / `include/utils.hpp`: command-line parsing and output filenames.
- `src/progress.cpp` / `include/progress.hpp`: iteration-progress display.
- `src/algebra_compat.cpp` / `include/algebra_compat.hpp`: thin wrappers retaining
  the historical Stable-Decomposition algebra names.
- `include/types.hpp`: the shared matrix/module aliases.

CMake compiles the reusable sources into `stable_pruning`. The command-line
program `lopper` links it through `pruning_cli`; the test executables link it
directly. The default CLI runs the module-based implementation. `--old` selects
the original matrix implementation, and `--compare` runs both.

## General operations now owned by Persistence-Algebra

| Historical helper | Library implementation / preferred object API |
| --- | --- |
| `matrix_reduction` | `reduce_matrix_family_modulo` in `mat_base.hpp` |
| `homSpace` | `homomorphism_lift_basis`; `module_hom_space_basis` for Hom classes |
| `End_d_0` | `End_d_0` |
| `zero_submodule`, `all_submodule` | matrix adapters; `Submodule::zero`, `Submodule::whole` |
| `submodule_sum` | free-target matrix adapter; `Submodule::sum` for a presented parent |
| `reduce_submodule` | adapter to `Submodule::minimize_generators` |
| `shifting_morphism` | `canonical_shift_lift`; `Homomorphism::canonical_shift` |
| shifting an existing map | `Homomorphism::shifted`, including all stored lifts |
| `image_contained_in_image` | legacy adapter to `Submodule::contains` in a shared free parent |
| `present_same_submodule` | `Submodule::equals`, including parent relations |
| containment in a presented parent | `Submodule::contains`, `is_contained_in` |
| `image(f,A,B,U)` (previously only declared) | `Homomorphism::image(submodule)` |
| `pruning_adaptive_restriction` | `hom_image_basis_indices`; pullback followed by quotient pushforward |
| `timed_with_progress` | shared exception-safe implementation in `grlina/general.hpp` |

Submodule containment is `S.contains(T)` in `grlina/module/submodule.hpp`;
both submodules must have the same parent object. Equality checks containment
in both directions. Presentation-level adapters live in the same header and
are also available through `grlina/graded_linalg.hpp`. Object operations
live in `module/submodule.hpp`, `hom_core_class.hpp`, and `hom_interface.hpp`.
All matrix templates require the graded CRTP contract.
Old Stable-Decomposition function signatures remain available through
`pruning.hpp` and link via `stable_pruning`; their mathematical implementations
are no longer duplicated here.

Adaptive restriction is a compatibility wrapper for the general Hom image-basis
operation in `grlina/hom_interface.hpp`. It passes the current I/K generator
lift as pullback and the target relations plus shifted I/K generators as a
quotient pushforward. The library composes and normalizes whole maps, selecting
original indices whose composites form an F2 image basis. The public
`hom_pullback_image_basis_indices` and `hom_pushforward_image_basis_indices`
wrappers also accept arbitrary compatible homomorphisms. Batched lazy lifting,
deterministic index order, sparse pivots, and dynamic thread budgets are shared
library behavior; pruning retains its iteration, profiling, and target choice.

## Mathematical distinctions and behavioral changes

Containment in a presented parent P solves `[P B] X = A`, with each solution
column restricted to degrees <= the corresponding degree of A. Equality tests
both inclusions. Free-target inclusion instead solves `B X = A`. These checks
require neither sorting nor a graded kernel. Parent-aware operations require
the same parent object to fix the ambient basis.

The old containment test compared kernel generator degree multisets. It is
replaced by the direct membership test above. The free-target sum adapter also
preserves the original ambient row basis; it no longer sorts that basis silently.

Matrix-family reduction treats matrices as coefficient vectors, not graded
columns. It preserves span(A), reduces B modulo A, and returns independent
representatives. Pivot positions are pairs of indices, so rectangular matrices
do not use the old mismatched flatten/unflatten convention. Reducers reference
stable input storage; surviving B matrices are moved only after reduction.

The shifted-map quotient identifies generator lifts modulo target relations
and transported endomorphisms. Unshifted maps are regraded into the shifted
target before reduction. `End_d_0(X, d)` takes the actual shift d;
the scalar Stable-Decomposition adapter uses `(d,d)`. The explicitly named
`End_2epsilon_0(X, epsilon)` adapter uses `(2*epsilon,2*epsilon)`, as required
by pruning. The selected Hom algorithm is `optimised` (A-1/2),
`full_restriction` (A), or `hom_exactness` (B).

Canonical shift maps subtract the shift from target generator degrees. They
include identity lifts at every stored projective group, reject inadmissible
shifts, and retain the module's resolution. Shifting an existing homomorphism
translates both modules and all supplied lifts without modifying the originals.

When the additional lift family is empty, both matrix modes return the pair
`(M, ker(eta))`, where `eta: M -> M(2*epsilon)` is the canonical shift map.
The timer joins its worker on exceptions and wakes immediately on completion.

## Epsilon selection and shift convention

All pruning entry points take epsilon. By default, the CLI uses 1% of each
bounding-box side across generator and relation degrees. Each coordinate is
scaled separately. Empty presentations give the zero vector, and a zero-length
side gives a zero component. `--epsilon-percent P` changes the percentage;
`--epsilon-vector` supplies one absolute value per parameter, while `--epsilon E`
uses E in every coordinate. These modes are mutually exclusive. Negative,
nonfinite and non-doublable values are rejected.

The iteration obtains the componentwise shift `2 * epsilon` from
`pruning_shift(epsilon)`. The shifted module, additional lifts and every canonical
image use this same shift. The final result is `(I/K)(-epsilon)`.
Output filenames and logs identify epsilon; the log also prints the doubled shift.
General-purpose homomorphism shifting in Persistence-Algebra continues to take
an actual shift amount and does not double it implicitly.

The CLI accepts `--delta` as an alias for `--epsilon`.
`delta.hpp`, `get_delta` and `calculate_delta_from_matrix` remain available for
source compatibility. The hand-checked fixtures use historical filenames;
their [README](../test_presentations/tests_with_solutions/README.md) explains the
corresponding epsilon values.

## Tests

`Persistence-Algebra/tests/presentation_operations_test.cpp` has handmade cases
for incomparable generator degrees, equality only modulo relations, unsorted
ambient bases, no-kernel R4 containment, rectangular matrix families, shifted
lifts, retained resolutions and restricted images. The existing module tests
continue to cover the underlying kernel/minimization machinery.

Stable-Decomposition's `algebra_adapters_test.cpp` exercises every old wrapper,
zero-scale quick pruning, and timer success/reference/void/move-only/exception
paths. `epsilon_test.cpp` checks empty, degenerate, row-only and mixed-degree
heuristics and explicit overrides. Nonzero handmade free-module examples distinguish epsilon
from 2*epsilon and test the final translation in both quick and normal modes.
The executable-level CMake test verifies extraction, overrides, compatibility
flags, zero epsilon and clean rejection of invalid inputs. Existing pruning
integration tests remain.

## Coordinate grids

`include/module_pruning.hpp` contains the existing high-level module iteration
as a matrix template. `pruning.hpp` exposes it alongside the compiled R2 wrappers:

```cpp
#include "pruning.hpp"
#include <grlina/matrices/grid.hpp>

using Matrix = graded_linalg::GridGradedSparseMatrix<double, 2, int>;
using Module = graded_linalg::Module<Matrix>;
Matrix matrix(existing_r2_presentation);
Module result = stable_decomposition::pruning(Module(std::move(matrix)), 0.25);
```

The algorithm uses real epsilon amounts through the module and homomorphism
interfaces. It never reads or writes degree storage. The grid stores real
coordinate values, while row and column degrees contain integral grid indices.
The dimension is a template parameter; the third parameter selects the index type.
These grid matrices use vector columns. CSC callers use
`R2GradedSparseMatrix<Index, CSCStorage<Index>>` with physical double degrees.
CSC inputs are converted once to vector columns before pruning, including all
stored resolutions. Final modules and pruning-pair embeddings are packed back
into CSC. Pair outputs retain the original parent object, and conversions
preserve physical degrees, resolution maps, and resolution completeness. Profiling
continues to measure the editable algorithm; storage conversion is outside its
phase timings.

Two-parameter kernels reuse the existing grid scheduler. For dimension `d >= 3`,
the kernel routine freezes the first `d - 2` coordinates at relevant grid values,
runs the native two-parameter kernel on each slice, then lifts and filters its
generators. The number of slices can grow exponentially. These generators need
not form a free module, so completing a resolution may require repeated kernels.

`tests/functional/dynamic_grid_pruning_test.cpp` compares the shared algorithm against R2
using nonuniform grids and fractional shifts, including one- and three-parameter
instantiations. It also
checks independent grids, canonical maps, epsilon functors, resolutions and
Hilbert queries. `tests/functional/csc_pruning_boundary_test.cpp` runs with CSC runtime
performance diagnostics enabled and checks that pruning produces no mutation
warnings, preserves input storage, and returns pair embeddings with their
original parent lifetime. The CLI defaults to two parameters; configure
`PRUNING_PARAMETER_COUNT` at build time to use another number of parameters.
