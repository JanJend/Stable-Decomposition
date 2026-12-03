# lopper

lopper computes the pruning of multiparameter persistence modules in any number
of parameters, as defined by Håvard Bakke Bjerkevik in
[*Stabilizing decomposition of multiparameter persistence modules*](https://arxiv.org/abs/2305.15550).

The program is written in C++ and takes a presentation or projective resolution
in SCC format as input. It returns a minimal presentation of the pruning, also
in SCC format. Computations are over the field F2. With AIDA, it can compute
indecomposable decompositions of the input module and its pruning.

The [reviewer walkthrough](experiments/README.md#reviewer-walkthrough) gives small
examples of the four experiment families: runtime, optimisation, endomorphism
space sizes, and I/K generator growth. The algorithms are described in the
[optimisation notes](explanations/benchmark_optimizations.pdf).

## Build

lopper builds on Linux and macOS. You will need a C++17 compiler, Git, CMake 3.28
or newer, and Boost (timer, graph and chrono). Install doctest to run the full
test suite.

```sh
# Ubuntu
sudo apt-get install build-essential cmake git libboost-timer-dev libboost-graph-dev doctest-dev
# macOS with Homebrew
brew install cmake boost doctest
```

From the repository root, run:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

This produces `build/lopper`. CMake downloads Persistence-Algebra and AIDA as
needed and includes them in the build; you do not have to build them separately.
CLI11 is taken from AIDA or the system, or downloaded if neither provides it.
Downloads go into `build/_deps/` and use the revisions specified in
[CMakeLists.txt](CMakeLists.txt) and [cmake/Dependencies.cmake](cmake/Dependencies.cmake).

If you already have sibling checkouts named `Persistence-Algebra` and `AIDA`,
CMake uses those instead. To use the pinned versions for reproducing the
experiments, build from a checkout without these siblings. You can also select
local copies with `-DPERSISTENCE_ALGEBRA_DIR=../Persistence-Algebra` and
`-DAIDA_DIR=../AIDA`. For an offline build, provide the dependencies locally and
set `-DPRUNING_FETCH_DEPS=OFF`.

### Number of parameters

The default build is for two parameters. The number of parameters is fixed at
compile time; to build for three, for example, use:

```sh
cmake -S . -B build/3d -DCMAKE_BUILD_TYPE=Release -DPRUNING_PARAMETER_COUNT=3
cmake --build build/3d --target lopper --parallel 2
./build/3d/lopper input-3d.scc --epsilon-vector 0.05 0.002 0.1 --aida
```

`PRUNING_PARAMETER_COUNT` can be any positive integer and must match the number
of parameters in the input. Pruning and AIDA decomposition work in any number of
parameters. Hilbert function plots and the original implementation (`--old` and
`--compare`) are only available for two parameters.

## Run

To try lopper on one of the included presentations:

```sh
./build/lopper test_presentations/test1.scc
```

By default, each component of epsilon is 1% of the corresponding side of the
bounding box of all generator and relation degrees. You can change this
percentage or give epsilon explicitly:

```sh
./build/lopper input.scc --epsilon-percent 0.5
./build/lopper input.scc --epsilon-vector 0.05 0.002 -o results/pruned.scc
./build/lopper input.scc --epsilon 0.01
```

`--epsilon-vector` takes one value per parameter, in the same units as the input
degrees. `--epsilon E` (also `-e E` or `--delta E`) uses E in every coordinate.
Choose one of these three ways of specifying epsilon; values must be finite and
nonnegative. A bounding-box side of length zero gives an epsilon component of
zero.

The pruning computation uses the shift `2 * epsilon` and translates its result
by `-epsilon`. For example, with a bounding box of size 100 by 10, the default
epsilon is `(1, 0.1)` and the shift used internally is `(2, 0.2)`.

The output is a minimal presentation in SCC format. Use `-o` to choose its path;
missing directories are created automatically. Otherwise it is saved beside
the input with a suffix such as `_pru0.0500_0.0020.scc`. If all components of
epsilon are equal, the suffix contains just one value, e.g. `_pru0.0100.scc`.

### Plots and decompositions

For Hilbert function plots and AIDA decompositions as well as the pruned module:

```sh
./build/lopper input.scc -e 0.05 --hilbert --aida -o results/pruned.scc
```

This writes `results/pruned.scc` together with:

- `pruned_input_hilbert.png` and `pruned_output_hilbert.png`, using the same axes and colour scale;
- `pruned_input_decomposition.sccsum` and `pruned_output_decomposition.sccsum`, with a presentation for each indecomposable summand;
- `pruned_decomposition_comparison.txt`, comparing summand counts, types and graded Betti signatures.

Matching Betti signatures do not establish that two summands are isomorphic.
To save decompositions as block-diagonal presentations instead, add
`--aida-output block-diagonal`. This replaces each `.sccsum` by an SCC
presentation and a `.summands` file listing the blocks.

### Threads and other options

lopper uses one thread by default. To use four, for example, add `--threads 4`.
This controls parallel work throughout pruning and, with `--aida`, the
decomposition step. It requires no additional build settings or OpenMP.
`--parallelise N` is an alias for `--threads N`; `--no-parallelise` selects one
thread. If several are given, the last takes effect.

The I and K iterations share the available threads. When one finishes, the
other can use all of them. IFast keeps the I constraints sequential, but other
parts of the computation can still run in parallel. Timings reported by
`--profile` can overlap and should not be added together.

| Option | Description |
| --- | --- |
| `--image-size 1000` | Set the Hilbert plot resolution; default 500, range 128–2048. |
| `--no-output` | Omit the pruned SCC file, but keep any requested plots and reports. |
| `--profile` | Print timings and optimisation settings. |
| `--memory-limit-mb 4096` | Stop when sampled memory use exceeds 4096 MiB; default 0 disables the limit. Uses physical footprint on macOS and RSS elsewhere. |
| `--old` | Use the original matrix implementation; `--quick` selects its quick mode. |
| `--compare` | Run both implementations, compare timings and output invariants, and save the newer implementation's result. |
| `--help` | List all command-line options. |

`--compare` writes a separate `*_pruning_comparison.txt` report, which states
whether an exact isomorphism check was performed.

## Experiments

The [experiment instructions](experiments/README.md) cover runtime measurements,
optimisation comparisons, End/quotient dimensions, and I/K generator growth.
The immune-cell runtime experiment uses the
[nested Region 2 samples](experiments/README.md#controlled-region-2-series-nested-inputs-and-three-repetitions).
They include small examples, commands for reproducing the paper experiments,
and descriptions of the output files. Scripts for generating the inputs and
instructions for obtaining external datasets are in
[experiments/data/](experiments/data/README.md).

The optimisation benchmark adds the following steps to the baseline:
**Thm32, QDir, PSolve, Reuse, Nilp, E0O, Rest, IFast, Parallel**. Reuse denotes
ITargetReuse; IPreInt stays enabled throughout. All configurations through
IFast use one thread. The final configuration disables IFast and uses parallel
pruning, with 12 threads by default.

To run one case or preview the full benchmark:

```sh
python3 experiments/benchmark_optimization_case.py --dataset torus_gauss_640_1 \
  --percentage 0.5 --threads 12 --lopper build/lopper
python3 experiments/benchmark_optimizations.py --dry-run
```

The full benchmark runs up to eight single-threaded cases concurrently, then
runs the parallel cases one at a time. Concurrent cases share hardware resources,
which can affect their timings. See the
[benchmark protocol](experiments/README.md#optimization-comparisons-and-diagnostics)
for the input selection, timeouts, scheduling and how to resume a run.

## Optimisation options

The [optimisation notes](explanations/benchmark_optimizations.pdf) explain the
algorithms and their correctness. The following switches use the names from
those notes. Boolean switches can be disabled with `--no-`, for example
`--no-thm32`.

| Step | Option | Default and effect |
| --- | --- | --- |
| Thm32 | `--thm32` | On: work with the Hom quotient. |
| QDirect | `--q-direct` | On: compute the quotient in one solve when using Algorithm A-1/2. |
| ProjSolve | `--proj-solve` | On: compute only the kernel coordinates needed for preimages. |
| IPreInt | `--i-pre-int` | On: combine the I preimage and intersection computations. |
| Nilpotent | `--nilpotent` | On: use elementary-factor certificates. |
| E0Orbit | `--e0-orbit` | On: use disjoint-support sums and degree-zero endomorphism actions. |
| Restrict | `--restrict` | On: select independent map restrictions in I and K. |
| IFast | `--i-fast` | Off: the I target stays fixed during each pass. Enabling this updates it before each map. |
| ParallelHomB | `--parallel-hom-exactness` | Off: with multiple threads, override the chosen Hom algorithm with B. |

The default Hom algorithm is B (`--hom-algorithm hom-exactness`). The
alternatives are A-1/2 (`optimised`) and A (`full-restriction`). QDirect only
applies to A-1/2; A and B use two solves even when `--q-direct` is enabled.

With Restrict enabled, I selects independent restrictions in every pass.
For K, the default `--k-selection auto` stops selection if its estimated cost
outweighs the savings. Use `--k-selection always` to keep selecting, or `never`
to select only in I. `--no-restrict` disables selection in both loops.

Target reuse (`--i-target-reuse`), batched generator reductions (`--k-batch` and
`--i-reduce-batch`) and image filtering (`--k-filter`) are also on by default.
To compute the I preimage and intersection separately, use `--no-i-pre-int`.
These computations still support target reuse and ProjSolve.

`--all-optimizations` enables the main steps, including IFast and IPreInt. It
overrides the individual flags it sets, but preserves the chosen Hom algorithm,
thread count and search budgets. Searches with zero rounds remain off.

### Composition search limits

The default E0Orbit search uses these limits on each side:

| Option | Base value | Limits |
| --- | ---: | --- |
| `--e0-orbit-trials` | 128 | Candidate sums |
| `--e0-orbit-seed-terms` | 256 | Total input nonzeros per candidate |
| `--composition-pair-visits` | 524288 | Attempted supported pairs |
| `--composition-product-terms` | 65536 | Symbolic terms per multiplication |

These limits grow with the quotient dimension `q`. For
`r = max(1, q / 17240)`, pair visits are multiplied by `r`, while trials and
seed terms are multiplied by `sqrt(r)` and rounded up. The product-term limit
stays fixed. Use `--no-budget-scale` to treat the values as absolute limits;
`--budget-scale` restores scaling. Direct factor checks have a separate limit
of 262144 candidate visits per side.

Two further searches, NilpotentSample and E0BroadOrbit, are off by default.
Positive `--nilpotent-sample-rounds` or `--e0-broad-orbit-rounds` enable them.
NilpotentSample samples products from strictly lowering endomorphisms and uses
at most half the shared pair-visit limit. E0BroadOrbit tries sums or random
subsets of the remaining quotient maps. Its optional size-dependent limits
are enabled by `--orbit-scale`, which is off by default.

`--no-composition-generators` disables all four composition searches.
`--no-nilpotent-reduction` disables only Nilpotent and NilpotentSample, leaving
E0Orbit and E0BroadOrbit unchanged. All searches use exact certificates and
complete the remaining quotient space, as described in the notes.

### Large dataset build

For large inputs, lopper can trade repeated computations for lower memory use
by streaming relation reductions and limiting the size of composition caches:

```sh
cmake -S . -B build/large-dataset-runtime -DCMAKE_BUILD_TYPE=Release \
  -DPRUNING_LARGE_DATASETS=ON -DPRUNING_WITH_AIDA=OFF
cmake --build build/large-dataset-runtime --target lopper --parallel 2
./build/large-dataset-runtime/lopper input.scc --epsilon-percent 1 --threads 12
```

`PRUNING_LARGE_DATASETS` is off by default. It computes the same pruning with
the same search limits, but can be slower on small inputs. `--help` shows which
version was built, and profiles record `large_datasets=0` or `1`. This build
setting is independent of `--memory-limit-mb`.

The production runtime benchmark builds and uses this version automatically if
any selected point set has at least 20000 points. Its `--large-datasets` and
`--no-large-datasets` options override that choice for the whole run. If you
provide an executable with `--lopper`, it must match the required build setting.

## Optional build settings

Pass these to CMake when configuring a build. Settings are remembered in that
build directory; changing one requires reconfiguration and rebuilding.

| Setting | Purpose |
| --- | --- |
| `-DCMAKE_BUILD_TYPE=Debug` | Include debug symbols and checks; produces `lopper_debug`. Default: `Release`. |
| `-DBUILD_TESTING=OFF` | Skip the tests. Default: `ON`. |
| `-DPRUNING_WITH_AIDA=OFF` | Build without AIDA decomposition support. Default: `ON`. |
| `-DGRLINA_USE_COMPACT_COLUMNS=OFF` | Use ordinary vector columns instead of compact storage. Default: `ON`. |
| `-DCLI11_INCLUDE_DIR=../CLI11/include` | Use a local directory containing `CLI11.hpp` or `CLI/CLI.hpp`. |
| `-DBoost_ROOT=/path/to/boost` | Choose a particular Boost installation. |

For example, to keep a debug build alongside the release build:

```sh
cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug
cmake --build build/debug --target lopper --parallel 2
```

`--parallel 2` controls compilation jobs; it is separate from lopper's
`--threads` option. On Apple Silicon, Boost must match the compiler's
architecture. If CMake finds the wrong installation, reconfigure with
`-U '*[Bb]oost*' -DBoost_ROOT=/path/to/boost`. OpenMP is optional, so a
`Could NOT find OpenMP` message can be ignored.

## Tests and source code

Tests are built by default and run with `ctest --test-dir build --output-on-failure`.
Some require doctest; the standalone regression tests also work without it.
See the [functional test instructions](tests/functional/README.md) and
[hand-checked examples](test_presentations/tests_with_solutions/README.md).

`main.cpp` shows the pruning workflow. The C++ API accepts coordinate and grid
matrices, including CSC storage, in any number of parameters fixed at compile
time. CSC matrices are converted to editable columns during pruning and
converted back on return. The [algebra extraction notes](docs/algebra-extraction.md)
describe the division between lopper and Persistence-Algebra.

### Implementation map

The algorithms in the optimisation notes are implemented in the following
files. Algebra paths are relative to the Persistence-Algebra checkout, either
beside this repository or in `build/_deps/persistence-algebra-src/`.

| Operation | Location |
| --- | --- |
| I/K passes, generator cleanup, IFast and worker groups | [include/module_pruning.hpp](include/module_pruning.hpp) |
| Map-family preparation, restriction and target reuse | [include/pruning_generators.hpp](include/pruning_generators.hpp) |
| Defaults and command-line controls | [include/pruning_options.hpp](include/pruning_options.hpp), [src/utils.cpp](src/utils.cpp) |
| Hom solvers and direct quotient | Algebra: `include/grlina/hom_algorithms.hpp` |
| Composition certificates, searches and quotient coordinates | Algebra: `include/grlina/hom_generators.hpp` |
| Projected kernels and shared relation reductions | Algebra: `include/grlina/graded_linear_system.hpp` |
| Map normal forms and independent restrictions | Algebra: `include/grlina/matrices/matrix_algorithms.hpp` |

The [LaTeX source](explanations/benchmark_optimizations.tex) of the optimisation
notes is included. When changing the algorithms or their defaults, update the
notes to match. To rebuild the PDF, run from `explanations/`:

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error benchmark_optimizations.tex
```

## Authors and license

[Håvard Bjerkevik](https://github.com/bjerkevik),
[Jan Jendrysiak](https://github.com/JanJend), and
[Fabian Lenzen](https://gitlab.com/flenzen).

Licensed under the [GNU General Public License v3.0 or later](LICENSE).
