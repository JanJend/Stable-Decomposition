# Functional tests

This folder contains the implementation, adapter, grid, storage, plotting, and
CLI tests. Module fixtures live in `test_presentations/` at the repository root.
The separate `tests/pruning_solutions_test.cpp` checks the hand-checked solutions.

Build and run all tests from the Stable-Decomposition directory:

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build -j 2
ctest --test-dir build --output-on-failure
```

The `tests` target and its associated CLI checks require doctest. The standalone
solution, comparison, storage, plotting, and CLI output tests do not.

## ThreadSanitizer

Use a separate build directory and a compiler with a working ThreadSanitizer
runtime. On macOS 26.4 and later, older Apple Clang runtimes can crash before
`main()` while inspecting the dynamic loader. LLVM 22.1.8 includes the
[upstream fix](https://github.com/llvm/llvm-project/pull/188913). This startup
failure also occurs in a program that only starts and joins an empty thread.

From the repository root, replace `/path/to/llvm` with the toolchain directory:

```sh
cmake -S . -B build-tsan \
  -DCMAKE_CXX_COMPILER=/path/to/llvm/bin/clang++ \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  '-DCMAKE_CXX_FLAGS=-fsanitize=thread -fno-omit-frame-pointer' \
  -DCMAKE_EXE_LINKER_FLAGS=-fsanitize=thread \
  -DCMAKE_DISABLE_FIND_PACKAGE_OpenMP=TRUE \
  -DPRUNING_WITH_AIDA=OFF -DBUILD_TESTING=ON
cmake --build build-tsan -j 4
TSAN_OPTIONS='halt_on_error=1:abort_on_error=0:external_symbolizer_path=/path/to/llvm/bin/llvm-symbolizer' \
  ctest --test-dir build-tsan --output-on-failure -j 1
```

The standard C++ worker paths are instrumented, including the concurrent
End_0/quotient solves, left/right composition searches, and product batches.
The optimization test compares serial and threaded results, tests supplied and
lazy quotient coordinates, and checks partial product/visit budgets. A detected
race fails the test; the commands do not install race suppressions.

## Comparing the two pruning implementations

From the Stable-Decomposition directory:

```sh
cmake -S . -B build/vscode-debug -DBUILD_TESTING=ON
cmake --build build/vscode-debug --target compare_pruning -j 2
./build/vscode-debug/compare_pruning
./build/vscode-debug/compare_pruning --epsilon 0.25 toy_example_2.scc
./build/vscode-debug/compare_pruning --epsilon 0.01 test_presentations/test1.scc test_presentations/test2.scc
ctest --test-dir build/vscode-debug -R '^compare_pruning_' --output-on-failure
```

With no filenames, the program uses `toy_example_1.scc`, `toy_example_2.scc`,
and `no_columns_test.scc` from the configured Persistence-Algebra checkout's
`test_presentations` directory. Bare filenames are also resolved there if they
do not exist in the current directory. Explicit paths can point to any input
accepted by the module reader. The default epsilon is **0.5**; the default is
the ordinary matrix algorithm (`quick=false`). `--quick` passes `true` to both
overloads, although the module implementation currently ignores this flag.

Both overloads receive independent copies of the same sorted presentation.
The program validates their outputs, reports runtimes and exact matrix equality,
then compares:

- Generator and relation counts and degree multisets after minimizing copies
  with the same minimizer (graded Betti degrees in homological degrees 0 and 1).
- Fibre dimensions of the original outputs on the Cartesian product of their
  combined critical coordinates, including points before and after the extrema.
  For finite presentation degrees, the full critical grid covers the regions
  where the Hilbert function can change. Axes exceeding 64 coordinates are
  sampled evenly and the report explicitly labels the grid as sampled.
- Exact module isomorphism of the minimized outputs.

Degree comparisons use exact doubles, so numerical discrepancies are visible.
Up to eight differing degrees and eight fibre mismatches are printed per input.
Different matrix entries alone do not fail the comparison: bases can differ.
Matching invariants **do not prove module isomorphism**, even on the full grid.
No presentation files are modified or written.

It also prints the same detailed iteration/operation timing table as the main
CLI's `--compare` option, with the usual progress bars enabled.
Use a Release build for performance comparisons.

Exit codes: **0** for isomorphic outputs and matching invariants, **1** for a mismatch, **2** for
invalid arguments or a caught runtime error. Multiple inputs are all checked
unless an underlying library assertion or abort terminates the process.

The `pruning_cli_outputs` CTest exercises SCC round trips, PNG output, CLI help
and option errors, and (when enabled) direct AIDA decomposition and comparison.
It covers two free summands and the zero module, writing fixtures under the
build directory. Build the `pruning` target before running this test.
