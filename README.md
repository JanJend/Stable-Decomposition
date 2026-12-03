# lopper

A C++ program for pruning multiparameter persistence modules. It reads an SCC
presentation or projective resolution and writes a minimal SCC presentation of
the pruned module. It can also plot Hilbert functions and compare decompositions
using AIDA in any selected parameter dimension.

For review, start with the [reviewer walkthrough](experiments/README.md#reviewer-walkthrough).
It covers a small example from each of the four experiment families, expected
outputs, and the commands for the full paper experiments.

## Build

Supported platforms are Linux and macOS. Install Git, CMake 3.28 or newer,
a C++17 compiler, and Boost (timer, graph and chrono). For example:

```sh
# Ubuntu
sudo apt-get install build-essential cmake git libboost-timer-dev libboost-graph-dev doctest-dev
# macOS with Homebrew
brew install cmake boost doctest
```

Then build from the repository root:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

The executable is `build/lopper`. CMake downloads missing Persistence-Algebra
and AIDA sources into `build/_deps/` at the exact revisions recorded in
[`cmake/Dependencies.cmake`](cmake/Dependencies.cmake) and `CMakeLists.txt`.
Neither needs a separate build. CLI11 is taken from AIDA or the system, or
fetched at a pinned revision when needed. Boost remains a system dependency.
The first configuration needs network access; subsequent builds reuse the sources.

Existing sibling checkouts are used without modification. Set
`-DPERSISTENCE_ALGEBRA_DIR=../Persistence-Algebra` and `-DAIDA_DIR=../AIDA`
to select other local checkouts explicitly. Set `-DPRUNING_FETCH_DEPS=OFF`
for an offline configuration, and `-DPRUNING_WITH_AIDA=OFF` to omit decomposition
support. A missing explicit checkout is an error. For release builds, use a
standalone checkout without siblings to test the pinned versions.

The default is Release mode with compact columns and AIDA enabled.
After changing C++ code, rerun `cmake --build build --parallel 2`.

To build the command-line program for a different number of parameters, set
`PRUNING_PARAMETER_COUNT` to any positive integer. For example, for three parameters:

```sh
mkdir -p build/3d
cd build/3d
cmake ../.. -DPRUNING_PARAMETER_COUNT=3
make lopper
cd ../..
./build/3d/lopper input-3d.scc --epsilon-vector 0.05 0.002 0.1 --aida
```

The executable accepts SCC input with that parameter count and writes the same
number of coordinates. `--epsilon E` applies E to every coordinate;
`--epsilon-vector` requires exactly that many values; percentage epsilon uses
every bounding-box side. The default parameter count is 2. `--aida` writes
decompositions and compares signatures using all coordinates. Hilbert PNGs
and the legacy `--old` / `--compare` controls still require two parameters.

The C++ pruning API supports coordinate and grid matrices in any compile-time
dimension, including CSC (compressed sparse column) storage. CSC inputs are
converted to editable columns for computation and packed again on return;
coordinate grids, scalar/index types, and resolution maps are retained.

## Run

For example, using an included input:

```sh
./build/lopper test_presentations/test1.scc
```

Choose epsilon as a percentage of the presentation's bounding box, or supply
its coordinates directly:

```sh
./build/lopper input.scc --epsilon-percent 1
./build/lopper input.scc --epsilon-vector 0.05 0.002 -o results/pruned.scc
```

`--epsilon-percent P` computes `(P/100 * Lx, P/100 * Ly)`, where `Lx` and `Ly`
are the bounding-box side lengths across all generator and relation degrees.
The default is 1%. A zero-length side gives a zero component; an empty
presentation gives `(0,0)`.

`--epsilon-vector X Y` supplies absolute amounts in the input's coordinate
units. The existing `--epsilon E` (or `--delta E`) is a shortcut for `(E,E)`.
These three input modes are mutually exclusive. Every component and percentage
must be finite and nonnegative, and the doubled shift must be representable.

Without `-o`, the result is saved beside the input as
`<input_name>_pru<X>_<Y>.scc`, with components written to four decimal places.
Equal components retain the shorter `_pru<E>.scc` name. Missing output
directories are created automatically.

The algorithm uses the componentwise shift `2 * epsilon` and translates
the final result by `-epsilon`. For a box of size 100 by 10, 1% gives epsilon
`(1,0.1)` and the internal shift `(2,0.2)`.

Pruning defaults to **one worker**, with computational parallelism off.
`--threads N` is the single parallelism control: `--threads 1` runs serially,
and a larger value enables every compatible parallel path within that total
worker budget. No separate I/K parallelization switches remain. This works
with the default build; no extra CMake settings or OpenMP are needed.
With `--aida`, AIDA decomposes the input and the pruned module with the same
number of threads; its output does not depend on it.
The same budget covers preparation: End_0 and the shifted Hom/quotient solve
run concurrently, and local degree computations, relation reducers, coefficient
normalization and reduction against the fixed quotient subspace use parallel
batches. Left and right composition-generator searches also share the budget;
lowering, seed and orbit products are evaluated in bounded parallel batches.
Pivot insertion and greedy seed choices retain their original order. The
left/right validity caches are separate, while quotient coordinates are prepared
lazily once and then shared read-only. Orbit search still requires positive
`--e0-broad-orbit-rounds`. The default Hom solver, Algorithm B, computes its
local reductions in parallel. With another `--hom-algorithm`,
`--parallel-hom-exactness` still uses B when more than one worker is used
(ParallelHomB). The pruning result is unchanged.
With multiple workers, I and K initially share that budget. When either loop
finishes, the remaining loop can use the full budget for subsequent parallel
batches. Running batches finish with their original worker count. This applies
to adaptive restriction batches and groups of constraints or images. Parallel
I and K grouping follow the worker budget automatically when enough work is
available. IFast retains sequential I constraints; other work still parallelizes. `--profile` reports the maximum budget used by
each loop; those maxima need not have occurred simultaneously.
With `--profile`, End_0/Hom quotient times and I/K phase times can overlap
and should not be added together. Composition side timings can overlap too.
Pair-visit budgets include every evaluated product in a final parallel batch,
even when an earlier result in that batch fills the span. Time limits are checked
between batches, with up to 32 products per worker in a batch; each side uses at
most its assigned worker count concurrently. Tiny product batches run serially.

Composition selection enables Nilpotent and E0Orbit by default.
E0Orbit has four CLI controls:

| Control | Base default | Meaning |
| --- | ---: | --- |
| `--e0-orbit-trials` | 128 | Candidate sums tried per side |
| `--e0-orbit-seed-terms` | 256 | Total input nonzeros per candidate |
| `--composition-pair-visits` | 524288 | Attempted supported pairs per side |
| `--composition-product-terms` | 65536 | Symbolic terms per multiplication |

For quotient dimension `q`, let `r = max(1, q / 17240)`. Pair visits scale by `r`;
trials and input entries scale by `sqrt(r)`, rounding upward. The term cap stays
fixed. Nonzero summands are already bounded by their total entry count, and
completed products by attempted pairs; neither has a separate cap.
Direct factor checks independently allow 262144 candidate visits per side;
sampled lowering and complement-orbit rounds default to zero. Smaller inputs
retain the 640-point calibration. Count options specify these base values;
use `--no-budget-scale` to interpret them as absolute limits. `--budget-scale`
restores automatic scaling. The
historical 640/1280 torus measurements
used the historical six-control policy; they are not timings of this simplification.
The removed `--composition-products` and `--structured-action-seed-basis` flags,
including their legacy aliases, are no longer accepted.

```sh
./build/lopper input.scc -e 0.01 --no-budget-scale \
  --e0-orbit-trials 128 --e0-orbit-seed-terms 256 \
  --composition-pair-visits 524288 --composition-product-terms 65536
```

### Optional outputs and controls

Add these only when you need them:

| Option | Use it to… |
| --- | --- |
| `--hilbert` | Save input and output Hilbert PNGs with shared axes and colour scale. |
| `--image-size 1000` | Change the Hilbert sampling grid size; default 500, allowed range 128–2048. |
| `--aida` | Decompose the input and output and save a comparison report. |
| `--aida-output block-diagonal` | With `--aida`, save each decomposition as AIDA's `-d` files instead of an `.sccsum`; default `sccsum`. |
| `--no-output` | Skip the pruned SCC while keeping requested images and reports. |
| `--profile` | Print operation timings and optimization settings. |
| `--threads 4` | Enable all compatible parallel work with four total workers; default 1 is serial. |
| `--hom-algorithm optimised` | Solve Hom with A-1/2 instead of the default Algorithm B. |
| `--memory-limit-mb 4096` | Stop if sampled peak memory exceeds 4096 MiB: macOS physical footprint (including compressed memory), otherwise RSS. Default 0 disables the limit. |
| `--old` | Run the original matrix implementation; add `--quick` for its quick mode. |
| `--compare` | Run both implementations and save timings and output checks; save the module implementation's result. |
| `--help` | Show all options. |

For SCC output, plots, and AIDA decompositions together:

```sh
./build/lopper input.scc -e 0.05 --hilbert --aida -o results/pruned.scc
```

This writes `results/pruned.scc` and, in the same directory:

- `pruned_input_hilbert.png` and `pruned_output_hilbert.png`
- `pruned_input_decomposition.sccsum` and `pruned_output_decomposition.sccsum`
- `pruned_decomposition_comparison.txt`

With `--aida-output block-diagonal`, each `.sccsum` is replaced by
`*_decomposition_block_diagonal.scc`, the minimal presentation with its rows and
columns permuted into blocks, and `*_decomposition_block_diagonal.summands`,
which lists the type, rows and columns of each summand as AIDA's `-d` does.
Both formats come from the same in-place decomposition, which builds one summand
at a time instead of giving every summand a copy of the input's grid.

AIDA compares summand counts, types, and graded Betti signatures. Matching
signatures do not prove isomorphism. `--compare` writes a separate
`*_pruning_comparison.txt`; it reports when an exact isomorphism check is skipped.

### Large dataset build

The normal build retains cached relation reductions for smaller inputs. To use
streaming batches and bounded composition caches, build a separate executable:

```sh
cmake -S . -B build/large-dataset-runtime -DCMAKE_BUILD_TYPE=Release \
  -DPRUNING_LARGE_DATASETS=ON -DPRUNING_WITH_AIDA=OFF
cmake --build build/large-dataset-runtime --target lopper -j 12
build/large-dataset-runtime/lopper INPUT.scc --epsilon-percent 1 --threads 12 --profile
```

`PRUNING_LARGE_DATASETS` defaults to `OFF`. The large variant preserves the algebra
and search budgets while recomputing some relation reductions to save memory.
It may be slower on small inputs. `--help` identifies the compiled variant and
profiles record `large_datasets=0|1`. This is independent of the process memory
limit and does not provide disk-backed matrices. Details and correctness are in
the **Streaming reductions for large inputs** subsection under relation-reduction
reuse in [the optimization guide](explanations/benchmark_optimizations.pdf).

The production runtime benchmark selects this build automatically when any
selected pointset has **at least 20000 points**. The whole invocation uses the
selected build. `--large-datasets` forces it; `--no-large-datasets` explicitly
retains the cached build. A supplied `--lopper` must match an automatic or forced
low-memory selection; an older frozen executable cannot switch its compiled
policy. This threshold is a conservative benchmark selection rule, not a byte
limit. Direct `lopper` invocations still use the variant they were built with.
`--memory-limit-mb 0` separately disables the process memory guard.

### Optimization switches

The paper names are the canonical CLI names. Prefix a boolean switch with
`--no-` to disable it; old spellings remain aliases.

| Step | CLI | Default |
| --- | --- | --- |
| Thm32 | `--thm32` | On; use the Hom quotient |
| QDirect | `--q-direct` | On; single shifted solve, acts only with A-1/2 |
| ProjSolve | `--proj-solve` | On |
| IPreInt | `--i-pre-int` | On; fuse the I preimage and intersection |
| Nilpotent | `--nilpotent` | On; elementary-factor certificates |
| E0Orbit | `--e0-orbit` | On; disjoint-support sums and ordinary End_0 actions |
| Restrict | `--restrict` | On for I and initially K |
| IFast | `--i-fast` | Off; target fixed throughout each I pass |
| Parallelise | `--parallelise N` | One worker; effectively off |
| ParallelHomB | `--parallel-hom-exactness` | Off; with more than one worker, B replaces another selected algorithm |

`--no-i-pre-int` computes and minimizes the ambient preimage before intersecting
it with the current I. It is an actual alternative algorithm path, so IPreInt
can now be measured independently. Both settings support ProjSolve, target
reuse, IFast, and compatible parallel groups.

Restrict is **not K-only**: I selects independent restrictions every pass;
K starts with selection and `--k-selection auto` may stop it for the remainder
of the call when it costs more than its estimated savings. Use
`--k-selection never` for I-only selection, or `always` to keep selecting for K.
`--no-restrict` disables selection in both loops.

Parallelise has the alias `--threads N`; `--no-parallelise` selects one worker.
With a fixed I target, worker groups independently evaluate subsets of the I
constraints and intersect their results. K groups independently accumulate image
sums. I and K phases can overlap. IFast keeps inner I constraints sequential;
K, preparation and other compatible work can still parallelise. Selection,
merges, memory bandwidth and available work limit scaling. The worker budget
also covers compatible Hom and composition preparation. The last worker control wins.

The explanation groups supporting optimizations with the algorithms they serve:
ITargetReuse (`--i-target-reuse`), KBatch (`--k-batch`), KFilter (`--k-filter`),
IReduceBatch (`--i-reduce-batch`) and BudgetScale (`--budget-scale`) default on.
NilpotentSample (`--nilpotent-sample`) and E0BroadOrbit (`--e0-broad-orbit`) default
off with zero rounds; positive `--nilpotent-sample-rounds` or
`--e0-broad-orbit-rounds` enable their searches. OrbitScale (`--orbit-scale`) is off.
Zero work budgets always mean off. The composition master controls all four
composition stages; `--no-nilpotent-reduction` gates only Nilpotent and
NilpotentSample. E0Orbit and E0BroadOrbit remain independent.

NilpotentSample samples supported products from strictly lowering members of the
endomorphism basis; these need not span the whole lowering ideal. It uses at most
half the shared action-pair allowance before E0Orbit. E0BroadOrbit tries broad
sums or random subsets of the remaining quotient maps; OrbitScale supplies its
optional dimension-dependent limits. Both searches use the same exact
certificates and complement completion as the main composition searches.
See `lopper --help` for their tuning parameters.

`--all-optimizations` enables the main algorithm steps including IFast and
IPreInt, preserves the worker count and budgets, and leaves zero-round searches
off. It is applied after parsing and overrides the algorithm flags it sets.
`--hom-algorithm` selects B (`hom-exactness`, default), A-1/2 (`optimised`),
or A (`full-restriction`); QDirect uses its two-solve fallback for A/B, so it
acts only with `--hom-algorithm optimised`. `--parallel-hom-exactness` uses B
instead of the selected algorithm when more than one worker is used.

### Benchmark and explanation

The paper benchmark uses ten configurations: baseline, then **+ Thm32, + QDir,
+ PSolve, + Reuse, + Nilp, + E0O, + Rest, + IFast, + Parallel**.
Reuse means ITargetReuse; IPreInt stays on throughout. Every configuration through
IFast uses one worker globally. The last replaces IFast with global parallelism
(12 workers by default), and its factor compares the preceding IFast runtime
with this parallel runtime. Other policies stay fixed at production settings,
including zero rounds for NilpotentSample and E0BroadOrbit. Old timings remain
historical and are not mixed into the fresh `lopper-paper-table-v3` results.
The full rerun processes up to eight single-worker input/epsilon cases at once
(`--serial-jobs 8`). After all serial measurements finish, final Parallel cases
run alone, one at a time. Scheduling is recorded in the results and paper caption;
concurrent serial timings may be affected by shared hardware resources.

```sh
python3 experiments/benchmark_optimization_case.py --dataset torus_gauss_640_1 \
  --percentage 0.5 --threads 12 --lopper build/lopper
python3 experiments/benchmark_optimizations.py --dry-run
caffeinate -i python3 -u experiments/benchmark_optimizations.py
```

The full rerun selects the original torus H1 inputs at sizes 160, 320 and 640,
three seeds each, and epsilon 0.1% and 1%: 180 configurations before short-run
repeats. The deadline is eight hours **per measurement**, adjustable with
`--timeout`. See [experiment instructions](experiments/README.md#optimization-comparisons-and-diagnostics)
for outputs, fixed settings and resume behavior.

The **[optimisation explanation](explanations/benchmark_optimizations.pdf)**
explains the pruning updates, smaller map families, restriction, preimage
computations, generator cleanup, target refresh, shared relation reductions and
parallelism. Correctness arguments accompany the algorithms; supporting
implementation details are grouped with them. Current defaults are summarized
in the guide, CLI controls are listed above, and source locations are listed
below. Experiment commands and protocols are documented in `experiments/README.md`.
Only this explanation PDF and its LaTeX sources are included in the release;
local reports and historical PDFs are excluded.

Its [source](explanations/benchmark_optimizations.tex) and shared defaults must
stay synchronized with the implementation, as required by [AGENTS.md](AGENTS.md).
Rebuild from `explanations/`:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error benchmark_optimizations.tex
```

### Implementation map

These are the entry points for the algorithms explained in the guide. Algebra
paths are relative to the Persistence-Algebra checkout, either beside this
repository or fetched into `build/_deps/persistence-algebra-src/`.

| Operation | Location |
| --- | --- |
| I/K passes, generator cleanup, IFast and worker groups | [include/module_pruning.hpp](include/module_pruning.hpp) |
| Map-family preparation, restriction and target reuse | [include/pruning_generators.hpp](include/pruning_generators.hpp) |
| Defaults and command-line controls | [include/pruning_options.hpp](include/pruning_options.hpp), [src/utils.cpp](src/utils.cpp) |
| Hom solvers and direct quotient | Algebra: `include/grlina/hom_algorithms.hpp` |
| Composition certificates, searches and quotient coordinates | Algebra: `include/grlina/hom_generators.hpp` |
| Projected kernels and shared relation reductions | Algebra: `include/grlina/graded_linear_system.hpp` |
| Map normal forms and independent restrictions | Algebra: `include/grlina/matrices/matrix_algorithms.hpp` |

## Tests

Tests are built by default. After `make`, run them from the repository root:

```sh
cd build
ctest --output-on-failure
cd ..
```

`ctest` runs the tests; `--output-on-failure` prints details for failures.
Installing doctest enables additional tests. The standalone regression tests
work without it. See [functional tests](tests/functional/README.md) and the
[hand-checked examples](test_presentations/tests_with_solutions/README.md).

## Optional build settings

Use these only for a specific build requirement. Inside `build/`, add the
setting to `cmake ..`, then run `make`. For example, to build with debug symbols:

```sh
cd build
cmake .. -DCMAKE_BUILD_TYPE=Debug
make
cd ..
```

This creates `build/lopper_debug`; use that path when running the debug build.

`-DNAME=value` sets a CMake configuration value. CMake remembers these settings
in `build/CMakeCache.txt`, so a later `cmake ..` keeps them. Change a value
explicitly to switch back.

| Setting | When to use it |
| --- | --- |
| `-DCMAKE_BUILD_TYPE=Debug` | Debug with symbols and checks. Set `Release` to return to the default. |
| `-DBUILD_TESTING=OFF` | Skip building tests. Set `ON` to restore them. |
| `-DPRUNING_WITH_AIDA=OFF` | Explicitly opt out of AIDA even when available. `ON` enables AIDA and fetches it if needed. CLI11 is still required. |
| `-DGRLINA_USE_COMPACT_COLUMNS=OFF` | Compare ordinary vector columns with the default compact storage. Set `ON` to restore compact columns. |
| `-DPERSISTENCE_ALGEBRA_DIR=/path/to/Persistence-Algebra` | Use an algebra checkout outside the sibling layout. |
| `-DAIDA_DIR=/path/to/AIDA` | Use an AIDA checkout outside the sibling layout. |
| `-DCLI11_INCLUDE_DIR=/path/to/include` | Supply the directory containing `CLI11.hpp` or `CLI/CLI.hpp` separately. |
| `-DBoost_ROOT=/path/to/boost` | Select a particular Boost installation if automatic discovery chooses the wrong one. |

For faster compilation, use `make -j4` to run up to four compile jobs. To build
only the command-line program, use `make lopper`. These commands run inside
`build/`. The `--threads` runtime option controls pruning workers separately.

On Apple Silicon, Boost must match the compiler's ARM architecture. If CMake
has cached the wrong Boost installation, add `-U '*[Bb]oost*'` alongside
`-DBoost_ROOT=...` to clear those cached paths. A `Could NOT find OpenMP` message
is harmless: OpenMP is optional.

## Further reading

- [Experiments](experiments/README.md): runtime measurements, optimization comparisons, End/quotient sizes, and I/K generator growth. Data-generation scripts live in [`experiments/data/`](experiments/data/README.md).
- [Functional tests](tests/functional/README.md): implementation comparisons and regression checks.
- [Algebra extraction](docs/algebra-extraction.md): the split between this project and Persistence-Algebra.

`main.cpp` shows the pruning workflow. Implementations live in `src/`, headers
in `include/`, and example inputs in `test_presentations/`.

## License

Licensed under the [GNU General Public License v3.0 or later](LICENSE).
