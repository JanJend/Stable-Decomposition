# Experiments

This is the execution guide for all retained experiments. Start with
[setup](#build-and-prepare-inputs), then choose the relevant section below.
Commands are run from the **Stable-Decomposition repository root**.

The retained experiments cover runtime, optimisation, End/quotient sizes, I/K generator growth,
and pruning individual non-interval summands.
Their measurement commands are:

| Script | Purpose | Selection |
| --- | --- | --- |
| `benchmark_runtime.py` | [Pruning runtime and immune-cell paper figure](#runtime) | `--production`, `--paper-immune`, `--families`, `--datasets`, `--sizes`, `--percentages`, `--colorectal-max-points` |
| `benchmark_generator_sizes.py` | [I/K generator growth for every supported model](#ik-generator-growth) | `--models`, `--sizes`, `--parameters`, `--percentages` |
| `benchmark_end_quotient.py` | [End/quotient dimensions, reduction pipeline, or method comparison](#endquotient-measurements) | `--measure`, `--families`, `--sizes`, `--percentages` / `--epsilon-range`, `--output` |
| `benchmark_optimizations.py` | [Named optimization contributions across torus inputs](#optimization-comparisons-and-diagnostics) | `--threads`, `--manifest`, `--lopper` |
| `benchmark_optimization_case.py` | [Named optimization contributions on one input](#single-input-optimization-comparison) | `--dataset`, `--percentage`, `--threads` |
| `prune_noninterval_summands.py` | [Prune non-interval summands, then run AIDA](#prune-non-interval-summands-of-a-colorectal-decomposition) | One `.sccsum` or `--colorectal-max-points`; explicit epsilon or percentage |

The two plotting commands are `plot_generator_sizes.py` (I/K growth) and
`plot_immune_runtime.py` (the paper's runtime/iteration figure).
`benchmark_optimization_case.py` is the single-input version of the optimisation
experiment. Shared code and regression checks live in `support/`; input
generation and galleries live in `data/`.

For input preparation, see [Harvard crops](#harvard-colorectal-cancer-immune-cell-crops),
[large synthetic clouds](#large-synthetic-3d-point-sets), and the
[data guide](data/README.md) for all generators and external sources.
`--help` lists each script's controls.
The review checkout contains source code, small prepared inputs and test fixtures.
It does not include local benchmark result archives or large raw downloads.
The commands below generate new results; historical timings should be compared
using the settings recorded with those measurements. Sampling details are in
[data/README.md](data/README.md).

## Reviewer walkthrough

Complete [setup](#build-and-prepare-inputs) first. Use a fresh checkout without
sibling dependency repositories so CMake selects the pinned versions. Run the
following from the repository root with the Python environment activated:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
mkdir -p experiments/results/reviewer
./build/lopper test_presentations/test1.scc --epsilon-percent 1 --threads 1 \
  -o experiments/results/reviewer/pruned.scc
export MPLBACKEND=Agg
python -B -m experiments.support.check_data
```

CTest should report no failed tests, the CLI should write `pruned.scc`, and the
data check should print `PASS`. The [hand-checked solutions](../test_presentations/tests_with_solutions/README.md)
are exercised by CTest. No Harvard download or Function-Delaunay installation is
needed for these checks or the four small examples below.

```sh
# Runtime: three prepared 20-point torus inputs, one measurement each.
python -B experiments/benchmark_runtime.py --families torus_gauss --sizes 20 \
  --percentages 1 --threads 1 --repeats 1 --timeout 30 \
  --output-dir experiments/results/reviewer/runtime

# Optimisation: one small input, one measurement per configuration.
python -B experiments/benchmark_optimization_case.py --dataset torus_gauss_20_1 \
  --percentage 1 --threads 2 --repeats 1 --timeout 30 \
  --output-dir experiments/results/reviewer/optimisation

# End/quotient sizes: dimensions and a table/plot for one small input.
python -B experiments/benchmark_end_quotient.py --families torus_gauss --sizes 20 \
  --percentages 1 --output both --timeout 30 \
  --output-dir experiments/results/reviewer/end_sizes

# I/K growth: record the generator counts and draw their plot.
python -B experiments/benchmark_generator_sizes.py --models gauss_clust --sizes 20 \
  --parameters 2 --percentages 0.5 --threads 1 --timeout 30 \
  --output-dir experiments/results/reviewer/ik_growth
python -B experiments/plot_generator_sizes.py \
  --input experiments/results/reviewer/ik_growth/results.csv
```

Missing default experiment executables are built automatically. These are small
execution checks, not the paper's measurement protocol: worker budgets and input
sizes are deliberately reduced. The 30-second limit applies to each worker run;
compilation and report generation are additional. Expect successful measurement
statuses, not a particular runtime on different hardware.

| Example output directory | Files to inspect |
| --- | --- |
| `reviewer/runtime/` | `table.csv`, `summary.csv`, profiles and `observations.jsonl` |
| `reviewer/optimisation/` | `readable_results.csv`, `step_factors.csv`, `benchmark_results.tex` |
| `reviewer/end_sizes/` | `results.csv`, `results.tex`, `results.png` |
| `reviewer/ik_growth/` | `results.csv`, `generators.csv`, `steps.csv`, `generator_sizes_loglog.png` |

All directories above are under `experiments/results/`. Failed or timed-out
measurements are recorded explicitly; do not interpret them as zero runtimes or
zero-dimensional spaces. More focused correctness checks are listed under
[regression checks](#regression-checks).

For the full experiments, use the following protocols and their documented
defaults. Full runs can take many hours; runtime experiments with `--timeout 0`
have no deadline. The optimisation sweep's default eight-hour deadline is per
worker run, not for the entire sweep. Record CPU, RAM, OS and compiler alongside
the generated settings, hashes and logs when comparing performance.

| Paper experiment | Reproduction instructions | Main output |
| --- | --- | --- |
| Runtime and iteration counts | [Runtime](#runtime): `--paper-immune`; Harvard crops require the [data setup](data/README.md#harvard-crc-atlas) before `--colorectal-max-points` | `results.csv` and runtime/iteration plots |
| Optimisation contributions | [Optimisation comparisons](#optimization-comparisons-and-diagnostics): `benchmark_optimizations.py` | `optimization_step_impact_table.tex`, `step_factors.csv` |
| End/quotient dimensions | [End/quotient measurements](#endquotient-measurements): select dimensions, pipeline or method comparison | `results.csv`, tables and plots |
| I/K generator growth | [I/K generator growth](#ik-generator-growth): select the documented models, sizes and percentages, then plot the resulting CSV | `results.csv`, generator traces and `generator_sizes_loglog.*` |

The [optimisation guide](../explanations/benchmark_optimizations.pdf) explains the
algorithms and current defaults. The named-switch optimisation experiment fixes
its own solver/settings; those measurements should not be relabelled as timings
of the production defaults.

## Build and prepare inputs

First install the C++ prerequisites in the [repository build instructions](../README.md#build):
Git, CMake 3.28 or newer, a C++17 compiler and Boost. The initial CMake
configuration may download dependencies. LaTeX/`latexmk` is optional for compiling
generated table/report sources to PDF.

Use Python 3.11 or newer in a virtual environment:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r experiments/requirements.txt
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target lopper --parallel 2
```

Missing default executables are built automatically by the runtime, optimisation,
End/quotient and I/K runners. They share `build/`; no `build/local-release`
configuration is needed. An explicit executable path must already exist.
These missing-tool checks do not rebuild an existing executable after source
changes; rerun the build command in that case. The production runtime modes
instead configure and rebuild their selected executable before measuring, unless
an explicit `--lopper` is supplied.
To build all experiment tools ahead of time:

```sh
cmake --build build --target lopper random_module pruning_random_runtime pruning_torus_runtime hom_reduction_benchmark end_quotient_benchmark experiment_hilbert --parallel 2
```

The small versioned presentations are ready to use. Optional raw sources and
large Harvard inputs are supplied by the user; follow [data setup](data/README.md#external-sources)
before selecting those datasets. Generation requires the separate optional
Function-Delaunay tool; it is unnecessary when using existing presentations.

All data-generation and input-plotting scripts live in [`data/`](data/README.md).
The shared bundle is `experiments/data/manifest.csv`. Geometric family names are
`torus_gauss`, `torus_uni`, `gauss_clust`, `gauss_clust5`, `S2`, and `immuno`, using H1, H1, H0, H0,
H2, and H1 respectively. Synthetic inputs normally have three seeded samples. Prepare presentations for all selected families/sizes before measuring them.
End/quotient and I/K measurements use synthetic sample 1; runtime uses all prepared
samples. Epsilon percentages scale each presentation bounding-box side separately;
pruning uses the resulting shift `2*epsilon`.

`data/generate_hypoxic_subsamples.py` prepares nested Region 1 samples at 5120 and
10240 points and compares their H1 Hilbert functions with the full cloud. Pass
its separate manifest to a measurement command to use that bundle.
`data/plot_pointsets.py` creates the shared input/Hilbert gallery.

```sh
python -B experiments/data/generate_hypoxic_subsamples.py --sizes 5120 10240 --seed 42
```

## Running and saving an experiment

1. Activate the Python environment above in each new terminal, and prepare the
   selected inputs. Existing SCC presentations do not need to be regenerated.
2. Choose a command from the relevant section. Select datasets, percentages and
   resource limits explicitly when departing from that section's protocol.
   `--threads 12` sets a worker budget only for commands that expose it; the
   optimization sweep also has its separate `--serial-jobs` schedule.
3. For runtime and the full optimization sweep, append `--dry-run` first to
   validate the selection and print the plan. It may build an executable but
   performs no measurements. The other measurement scripts have no dry-run mode.
4. Run timing experiments separately from other compute jobs. On macOS, prefix
   a measurement command with `caffeinate -i` to prevent idle sleep; omit that
   prefix on Linux. Defaults and per-process limits are given in each section.
5. Keep the CSV, settings, logs and recorded executable/input identities together.
   Use the plotting commands below to regenerate figures from measurements.

Every measurement script accepts `--output-dir`. All default measurement
directories are beneath `experiments/results/`, which is ignored by Git.
Restart behavior differs between experiments:

| Experiment | Repeating the command |
| --- | --- |
| Runtime and full optimization sweep | Resumes matching results; changed settings/code/input identity select a separate archive. |
| Single-input optimization comparison | Resumes matching results; changed settings, executable or input require a fresh output directory. |
| I/K growth and End/quotient measurements | Starts a new timestamped run; the top-level CSV is updated for that run and previous CSVs are preserved in its archive. |
| Non-interval summand pruning | Requires a new output directory; an existing directory is refused. |

Read recorded statuses before interpreting a run as complete. Timeouts, guard
exits and worker failures do not supply a completed runtime. Preserve historical
settings when comparing versions; rebuilding a worker does not make old timings
measurements of the new code.

## Harvard colorectal-cancer immune-cell crops

```sh
python -B experiments/data/generate_harvard_crops.py
```

This prepares **14 nested spatial crops**, at 20, 40, 80, 160, 320, 640, 1280,
2560, 5120, 10240, 20480, 40960, 81920 and **163840** points, from the 187688 cells
flagged `CD45p == 1` in Harvard atlas section **CRC1_097**. The centre is the
observed immune cell nearest the coordinate-wise median of the full CD45+
cloud. Each crop takes the nearest requested number of cells; distance ties
are resolved by x, y and source row. Original `Xt,Yt` coordinates are retained.
The authors' [coordinate loader](https://github.com/labsyspharm/CRC_atlas_2022/blob/146d02f4f267c1674b1a787cb2748f7d9f2d7d77/CyCIF_scripts/CycIF_readwholeslide_batchV6_20210807.m#L35-L80)
converts image coordinates to micrometres before constructing `Xt,Yt`.

Gaussian KDE bandwidth is selected **separately for every crop** by maximizing
leave-one-out mean log density over 25 widths from 1/64 through 4 times the
isotropic Scott reference, `sqrt(mean(sample coordinate variances))*n**(-1/6)`.
Selection uses all queries through 4096 points, then 1024 deterministic seed-0
queries, each evaluated against every other point. KDE is refitted on each
crop, includes self contributions, and uses the existing exact/ball-tree
implementation. The stored third column is negative min-max normalized **log
KDE**, normalized independently per crop. Coordinates are nested; density
grades are not restrictions of one common field.

Inputs are `data/point-sets/immuno/HarvardCRC1_097_CD45_crop_<size>.txt`;
minimal H1 presentations are in `data/presentations/immuno/`, with `_H1.scc`
suffixes. The command runs Function-Delaunay with `--minpres 1`, which invokes
mpfree, and adds entries to the shared `data/manifest.csv`. Source row numbers,
crop radii, selected widths, hashes and generation logs are retained under
`data/sources/harvard_crc_atlas_2022/`. Its `dataCRC1_097.zip` is the concatenation
of the five archive parts in the [authors' release](https://github.com/labsyspharm/CRC_atlas_2022/tree/146d02f4f267c1674b1a787cb2748f7d9f2d7d77/data_example_CRC1_097);
the command checks the verified archive hash before reading it. Existing
matching presentations are reused. Check crop selection and KDE with
`python -B -m experiments.support.check_harvard_crops`.

## Prune non-interval summands of a colorectal decomposition

The completed colorectal AIDA decompositions are stored in
`experiments/data/aida_harvard_crc_20261202T211605Z/full_sums/`, named
`HarvardCRC1_097_CD45_crop_<size>_H1.sccsum`. These contain **every** indecomposable,
including intervals. Individually exported, independently classified non-interval
presentations are in
`experiments/data/presentations/immuno/HarvardCRC1_097_CD45_crop_<size>_H1_non_interval_aida_harvard_crc_20261202T211605Z/`.
The campaign's `results/*.json` files record timings, hashes and label corrections.

```sh
python -B experiments/prune_noninterval_summands.py \
  experiments/data/aida_harvard_crc_20261202T211605Z/full_sums/HarvardCRC1_097_CD45_crop_160_H1.sccsum \
  --epsilon-percent 1 --threads 12

# Increasing crops through 163840, completing both phases within each crop:
python -B experiments/prune_noninterval_summands.py \
  --colorectal-max-points 163840 --epsilon-percent 1 --threads 12 \
  --lopper build/paper-immune-runtime/lopper
```

Inputs must be **decomposed** `scc2020sum` files. A single input is accepted as a
positional argument; the colorectal option selects every doubling crop from 20
through the supplied maximum, using `--decomposition-dir` or the campaign above.
Missing crops are rejected. Each input's blocks must be minimal,
indecomposable, two-parameter presentations over F2; ordinary SCC input, resolutions,
and malformed blocks are rejected. The script validates the entire file before
pruning, and never modifies it. It relies on AIDA's indecomposability guarantee;
it does not run AIDA to verify arbitrary user-labelled blocks.

Choose exactly one scale: `--epsilon E` for an absolute diagonal vector,
`--epsilon-vector R D` for absolute coordinates, or `--epsilon-percent P`.
Percentages use each bounding-box side of the **whole decomposition**, including
interval summands, once. Every selected summand receives that same vector;
there is no rescaling to an individual summand. As elsewhere, the pruning iteration
shift is `2*epsilon`. For these colorectal inputs the first axis is spatial radius
in micrometres; the second is negative normalized log KDE, not a spatial coordinate.

Native AIDA interval flags were inaccurate in this saved campaign (946 corrected
labels). The script applies the same `bigraded-minimal-joins-v1` criterion used for
the existing exports and retains both reported and checked types. For a minimal
indecomposable bigraded F2 presentation, one generator gives an interval. Otherwise
the minimal births, sorted by increasing first coordinate, must strictly decrease
in the second, and every consecutive pair must have a two-entry relation at its
coordinatewise join. These conditions characterize intervals under the stated
assumptions: at any grade the active generators form a consecutive subsequence,
whose join relations identify them. Additional relations can kill this rank-one
module; its support is order convex, and indecomposability makes it connected.
Conversely, an interval's minimal births are an antichain, and consecutive births
must be identified at their join. The regression check includes a false native
interval flag with a two-dimensional fibre.

The experiment has a strict barrier within each crop:

1. Prune every checked non-interval summand, saving all results.
2. Only after phase 1 succeeds, run AIDA on each nonzero result and collect **all**
   resulting indecomposables, including free, cyclic and interval modules.

The next crop starts after both phases finish. One process runs at a time, with
12 workers by default for both pruning and AIDA. Thus the largest summands receive
the full requested worker budget without concurrent processes competing for it.

Results default to a fresh, gitignored directory under
`experiments/results/noninterval_pruning/`; `--output-dir` selects a new directory.
Existing directories are refused. Outputs are:

- `modules/*.scc`: minimal pruned presentations, including zero outputs.
- `modules.txt`: relative paths to **nonzero** pruned presentations, one per line.
- `index.csv`: source summand indices, reported/checked types, sizes, hashes,
  per-process wall times, output paths and errors.
- `decompositions/*.sccsum`, `aida_index.csv`: raw AIDA decompositions of the pruned
  modules, per-process times and hashes.
- `indecomposables/*.scc`, `indecomposables.csv`: every resulting indecomposable,
  with its original source summand, local component index and reported/checked type.
- `all_indecomposables.sccsum`: the combined list with checked type labels. It
  retains multiplicities and all types; it can itself be input to another round.
- `settings.json`, `summary.json`, `logs/`: common epsilon, classification corrections,
  input/executable hashes, executable help/defaults, progress and worker profiles.

Pruning can erase a summand or produce a decomposable module. Phase 2 therefore
decomposes every nonzero output; zero outputs stay recorded in `index.csv`.
The combined collection is published only after phase 2 succeeds. Original
interval summands are skipped; this experiment retains only the pruned non-interval
portion. It does not claim to compute the pruning of the original full direct sum.

The selected `--lopper` executable supplies the pruning algorithm defaults;
`build/lopper` is the default, with the shared missing-tool build behavior described
above. Build it again after changing C++ sources. A bounded-reducer build may be
selected explicitly with `--lopper build/large-dataset-runtime/lopper` for a single
file. In colorectal batch mode, crops with at least 20000 points use
`--large-lopper` (default `build/large-dataset-runtime/lopper`); this executable
must use streamed/bounded reducers. This shares the runtime benchmark's cutoff.
Both pruning builds must be prepared before the full sweep, and rebuilt after
source changes. `--aida` defaults to `build/aida/aida`, built automatically from
the pinned dependency when missing. AIDA must be enabled in the project build
(`-DPRUNING_WITH_AIDA=ON`, the default). To rebuild it explicitly, run
`cmake --build build --target aida --parallel 2`. No sibling checkout or Git
history is needed to run this experiment or its small regression check.
There is no timeout or memory cap by default. Optional `--timeout SECONDS` and
`--memory-limit-mb MIB` set a per-process deadline for both phases and a memory
guard for pruning, respectively. AIDA has no memory guard. Any failure stops the experiment;
completed files remain, and `summary.json` records that the run is incomplete.
Ctrl-C stops the active worker. Reruns use a new directory; there is no automatic
resume. The batch directory has a `results.csv` with separate pruning/AIDA totals
per crop and `batch_summary.json` with completion status. Each crop's summary
records phase start/finish times, total phase wall time and summed process wall
time separately. Process wall times include startup, loading, computation and
writing. Phase wall times additionally include parsing, validation and export;
neither is presented as an internal algorithm-only timer. Internal profiles stay
in the logs. Input hashes and the generator/relation degree multisets of each
AIDA result are checked before accepting it.

Small regression check (accepts `--lopper PATH` and `--aida PATH`):

```sh
python -B -m experiments.support.check_noninterval_pruning
```

## Large synthetic 3D point sets

Generate density-annotated point sets at 14 sizes, doubling from 20 through **163840**
points, in a separate experiment bundle:

```sh
python experiments/data/generate_data.py --families torus_gauss gauss_clust5 --seeds 42 \
  --pointsets-only --output-dir experiments/data/large_synthetic_3d_seed42
python experiments/data/plot_pointsets.py --pointsets-only --largest-only \
  --data-dir experiments/data/large_synthetic_3d_seed42
```

`torus_gauss` uses Gaussian noise (sigma 0.27) and 3% clipped Cauchy outliers;
`gauss_clust5` uses five Gaussian clusters in R3 and 5% clipped Cauchy outliers.
The requested count includes outliers. The original three-cluster family is
preserved. Files contain `x y z codensity`, and the manifest records seeds,
normalization, bandwidths, density methods and hashes. This command generates 28 seed-42 clouds; they are not bundled in the review
checkout. Generate presentations separately by omitting `--pointsets-only`.

NumPy is required, with scikit-learn for automatic ball-tree KDE above 4096
points (relative density tolerance 1e-6); Matplotlib creates the plots.
Torus bandwidth selection above 4096 points uses 1024 deterministic LOO queries
against all other points. Large plots pair a translucent 3D view with an XY
projection, both coloured by normalized KDE. The projection draws denser
points last; both views include every point. Open the bundle's
`pictures/index.html` for the largest examples. Full sampling details are in
[the sampling notes](data/README.md#large-synthetic-sampling).

## Runtime

### Controlled Region 2 series: nested inputs and three repetitions

This campaign uses only `LargeHypoxicRegion2.csv`: **20, 41, 80, 160, 320,
640, 1281, 2552, 5120, 10240 and all 21124 points**. One seed-42 permutation
defines every subsample, so each point set is contained in the next. Coordinates
stay in original units. Every cloud uses Gaussian KDE bandwidth 120, negative
min–max normalized log density, refitted per sample, and a minimal H1
Function-Delaunay presentation. This is one consistent preprocessing protocol;
the density values themselves are refitted rather than inherited from the full
cloud. The older mixture of small ROIs and hypoxic regions is a separate campaign.
Epsilon percentages scale each input presentation's bounding-box sides, using
the same convention as the other runtime experiments.

Prepare the full reference and nested modules (already prepared for the local run):

```sh
python -B experiments/data/generate_data.py --families immuno --sizes 20 \
  --datasets LargeHypoxicRegion2 --homology 1 \
  --output-dir experiments/data/hypoxic_region2_full_logkde120
python -B experiments/data/generate_hypoxic_subsamples.py \
  --dataset LargeHypoxicRegion2 \
  --manifest experiments/data/hypoxic_region2_full_logkde120/manifest.csv \
  --sizes 20 41 80 160 320 640 1281 2552 5120 10240 --seed 42 \
  --skip-hilbert-plots \
  --output-dir experiments/data/hypoxic_region2_nested_paper_sizes_seed42
```

The second command includes the full reference automatically. Source hashes,
sampling indices, settings, point clouds, presentations and generation logs
stay in the separate bundles. It does not modify the earlier inputs. This full
Region 2 module is newly prepared with the same log-KDE protocol as the samples;
do not substitute the legacy full Region 2 module with its older density setup.

For the local campaign, use the exact frozen low-memory executable from the
completed earlier Region 2 run (SHA-256
`24141a7ca12c39c0c011423ee217ebfcb27a86096176f946524612a9ce7ffb47`):

```sh
caffeinate -i python -u -B experiments/benchmark_runtime.py --production \
  --manifest experiments/data/hypoxic_region2_nested_paper_sizes_seed42/manifest.csv \
  --families immuno --percentages 1 5 10 --threads 12 \
  --large-datasets --repeats 3 --repeat-all --timeout 0 --memory-limit-mb 0 \
  --lopper experiments/results/immune_region2_21124_lowmem_noguard_eps1_5_10_threads12/lopper \
  --output-dir experiments/results/immune_region2_nested_eps1_5_10_lowmem_threads12_repeats3
```

Omit `caffeinate -i` on Linux. That frozen executable is a local archive artifact,
not part of the review checkout; elsewhere supply a built low-memory executable
with `--lopper` and retain its hash. Use the same executable for the entire sweep.
There are **33 input/epsilon cases and 99 measurements**, one process at a time,
with a global budget of 12 workers and no memory guard or process deadline.
`--repeat-all` takes all three attempts even after a slow or failed attempt;
plain `--repeats 3` retains the historical five-second cutoff. An interrupted
attempt is retried on resume. A case is marked `ok` only after all three runs
succeed; fewer successes remain partial or failed and are excluded from fits/curves.

The runner freezes inputs and the executable, checkpoints raw observations, and
resumes matching results. Append `--dry-run` to validate without measuring.
`results.csv` records the median, minimum and maximum pruning times, completed
repetitions and iteration counts. Automatic PNG/SVG/PDF plots show the median
with minimum–maximum runtime error bars. Input generation is excluded from the
timings. Existing single-measurement campaigns are preserved and are not mixed
into this run.

### Original ROI benchmark and historical extensions

To reproduce the paper's immune-cell runtime/maximum-iteration figure with the
current production implementation and all 12 cores:

```sh
python -u -B experiments/benchmark_runtime.py --paper-immune
```

This mode builds a fresh compact-column Release `lopper` in
`build/paper-immune-runtime/` before measuring. On Apple Silicon with Homebrew
under `/opt/homebrew`, it explicitly targets ARM64, including when the plotting
Python runs under Rosetta. It pins the exact eight H1 presentations from the old
figure: **20, 41, 80, 160, 320, 640, 1281, 2552 points**, with supplied
`n = generators + relations` equal to 34, 63, 168, 397, 1246, 2306, 5260, 11678.
Every input runs at **1%, 5%, 10%** of each generator/relation bounding-box side;
the pruning shift is twice that vector. These are 24 measurements, one at a time,
using a global budget of **12 computational workers**. Algorithm settings are the
executable's production defaults, including Hom B and fixed-target I; this mode
does not pass the all-optimizations shortcut or historical algorithm overrides.

Like the original figure, each case receives **one measurement** by default.
`--repeats N` optionally takes up to N, repeating only cases whose first pruning
time is at most five seconds. The default **20 GiB memory guard** matches the
previous immune run. There is **no time limit** (`--timeout 0`): the old 2552-point
10% case was censored after more than 9.9 hours. `--timeout SECONDS` adds an
optional per-process deadline. Run with other compute jobs stopped for comparable
timings; the launcher does not queue or pin CPUs. On macOS, prefix the command with `caffeinate -i` to prevent idle sleep.
Use the Python environment installed above.

Results are in `experiments/results/immune_paper_eps1_5_10_threads12/`: the regenerated
`runtime_and_max_iterations_eps1_5_10_clean.{png,svg,pdf}`, `results.csv`,
`fits.{csv,json}`, `report.txt`, complete profile logs, and raw
`observations.jsonl`. The executable, inputs and Python runner are copied and
hashed, with settings in `run.json`. The command resumes matching results;
changed code/settings create a separate archive. Ctrl-C stops the active worker;
that interrupted case is retried on resume.
`--paper-immune --dry-run` builds, verifies hashes and prints the 24-case plan
without running any pruning measurements. `--lopper PATH` explicitly substitutes
an already-built executable and skips the build.

The plotted runtime is the internal pruning `Total`, including Hom/quotient and
composition preparation, I/K, quotient presentation and final minimization.
Loading, data generation, building and reporting are excluded. Both outer-loop
counts include the final convergence check; the dotted curve is `max(I,K)`.
Zero means the loops were bypassed. The fit is equal-weight least squares of
log(time) on log(n), using one median per completed input/epsilon and excluding
unfinished or failed cases. Iteration counts are recorded as diagnostics; the
runner does not infer a distance bound from counts for reduced map families.

After the run, recreate the paper's layout with endpoint guides and readable time
ticks, without running any measurements:

```sh
python -B experiments/plot_immune_runtime.py
```

The PNG, SVG and PDF are saved in `output/figures/` with suffix `_threads12`.
Run the measurements first; the review checkout does not contain their result CSV.

Add the three measured hypoxic inputs (5120 and 10240-point Region 1 subsamples,
and the full 21124-point Region 2) with:

```sh
python -B experiments/plot_immune_runtime.py --extend-hypoxic
```

The extended figure has suffix `_threads12_to21124`. It checks input hashes,
worker versions and completed profile values, preserves gaps for failed runs,
and notes incomplete results rather than treating process elapsed time as a
completed pruning runtime. Input source identities are noted below the graph.
This command uses the three existing extension archives and requires their
worker identities to match the base run. It does not automatically include a
new low-memory rerun made with a different executable.

To include the completed low-memory Region 2 rerun at all three percentages:

```sh
python -B experiments/plot_immune_runtime.py --extend-hypoxic --region2-low-memory
```

This saves `runtime_and_max_iterations_eps1_5_10_threads12_to21124_lowmem.{png,svg,pdf}`
in `output/figures/`, alongside JSON source hashes and worker identities. The
21,124-point tick and figure note explicitly mark the build change; all earlier
measurements retain the original cached worker. The script checks the new
worker's hash and low-memory configuration and requires its three cases to have
completed. The earlier figure with the failed 10% attempt is preserved.

`--production` applies the same measurement settings to explicitly selected
datasets and epsilon percentages. For the prepared 5120-point Region 1 subsample,
first generate the subsample as described in the data guide, then run:

```sh
python -u -B experiments/benchmark_runtime.py --production \
  --manifest experiments/data/hypoxic_region1_subsamples_5120_10240_seed42/manifest.csv \
  --datasets LargeHypoxicRegion_subsample_5120 --percentages 1 5 10 --threads 12 \
  --output-dir experiments/results/immune_region1_5120_eps1_5_10_threads12
```

This selects exactly three new measurements, with one repetition, no time limit
and a 20480 MiB guard. It runs one case at a time and resumes matching results.
`--dry-run` validates the selection without measuring. Replace the percentage
list to sweep other epsilon values; every selected percentage is plotted.
This is a nested sample of the large Region 1 cloud (log KDE, bandwidth 120,
original coordinates), rather than another complete small ROI; its density
construction differs from the original eight clouds. The independent Harvard
5120-point crop is selected with `--datasets HarvardCRC1_097_CD45_crop_5120`
using the shared manifest. These sources should remain separately identified.

Production mode automatically selects a separate low-memory build when **any
selected input has at least 20000 points**; smaller selections use the cached
build. It uses the actual selected manifest inputs and one build for the complete
invocation. `--large-datasets` forces streamed relation reductions and bounded
caches; `--no-large-datasets` explicitly forces the cached build. To run
only the 20480-point colorectal crop at 1%, with 12 workers:

```sh
python -u -B experiments/benchmark_runtime.py --production \
  --datasets HarvardCRC1_097_CD45_crop_20480 --percentages 1 --threads 12 \
  --large-datasets --output-dir experiments/results/colorectal_20480_large_eps1_threads12
```

The build is `build/large-dataset-runtime/lopper`; `--dry-run` builds and verifies
without pruning. An explicitly supplied `--lopper` must report the large variant
when automatic or explicit low-memory selection is active. The old frozen paper
worker is rejected for large inputs unless `--no-large-datasets` is explicitly
supplied. It also works with the crop cutoff below, which selects
every crop up to the limit. The compiled reduction policy and the process memory
limit are independent; the usual resource options remain available.

To rerun the full **21124-point Region 2** at 1%, 5% and 10% using the current
low-memory implementation, with **no process memory guard**, run:

```sh
python -u -B experiments/benchmark_runtime.py --production \
  --datasets LargeHypoxicRegion2 --percentages 1 5 10 --threads 12 \
  --large-datasets --memory-limit-mb 0 \
  --output-dir experiments/results/immune_region2_21124_lowmem_noguard_eps1_5_10_threads12
```

This command builds the current Release sources; do not substitute the old paper
`--lopper` path. `run.json` records `relation_reducers` as `streamed/bounded` and
`memory_mb` as zero; actual worker profiles record `large_datasets=1`. It takes
one measurement per epsilon with no time limit, in a separate archive. Append
`--dry-run` to build and validate without starting these measurements.

### Uniform low-memory rerun of the earlier immune inputs

For the local campaign, `data/immune_paper_to10240_lowmem_rerun/manifest.csv`
selects the exact frozen inputs from the eight original paper measurements and
the 5120/10240-point Region 1 measurements. Its `selection.json` records their
archive origins, input hashes and the required executable hash. This prepared
bundle depends on the local historical archives; it is not part of the review
checkout.

Use the **frozen executable from the completed Region 2 low-memory run**, rather
than rebuilding current sources. Its SHA-256 is
`24141a7ca12c39c0c011423ee217ebfcb27a86096176f946524612a9ce7ffb47`.
Run from the repository root (omit `caffeinate -i` on Linux):

```sh
caffeinate -i python -u -B experiments/benchmark_runtime.py --production \
  --manifest experiments/data/immune_paper_to10240_lowmem_rerun/manifest.csv \
  --families immuno --percentages 1 5 10 --threads 12 \
  --large-datasets --repeats 1 --timeout 0 --memory-limit-mb 0 \
  --lopper experiments/results/immune_region2_21124_lowmem_noguard_eps1_5_10_threads12/lopper \
  --output-dir experiments/results/immune_paper_to10240_lowmem_noguard_eps1_5_10_threads12
```

This measures 20, 41, 80, 160, 320, 640, 1281, 2552, 5120 and 10240 points:
**30 measurements**, one case at a time, with 12 workers, no memory guard and
no time limit. `--large-datasets` explicitly keeps the low-memory policy for
the smaller inputs too. The resource settings and executable match the completed
21124-point run, whose three observations can be reused for a uniform figure.
Existing measurements are preserved in their original directories. The command
resumes matching results; append `--dry-run` to validate without measuring.

After the rerun completes, combine its 30 measurements with the three completed
Region 2 measurements and regenerate the full paper-style figure:

```sh
python -B experiments/plot_immune_runtime.py --uniform-low-memory
```

The plotter requires all 33 cases to have completed with the same executable
hash, 12 workers, streamed/bounded reducers and matching resource settings. It
also checks plotted runtimes and iteration counts against the worker profiles.
Outputs are PNG, SVG, PDF and provenance JSON in `output/figures/`, named
`runtime_and_max_iterations_eps1_5_10_threads12_to21124_uniform_lowmem.*`.
Earlier figures are preserved.

For the second runtime benchmark, select the prepared Harvard colorectal CD45+
`H_1` crops up to an inclusive point-count limit:

```sh
python -u -B experiments/benchmark_runtime.py \
  --colorectal-max-points 163840 --threads 12
```

This selects all 14 crops from 20 through 163840 points, in increasing size order.
For example, a limit of 80000 selects through 40960; 81920 includes that next crop.
This mode uses freshly built production defaults, **only 1% pruning**, one
measurement per input, one process at a time, no time limit and the 20480 MiB guard.
On macOS the guard measures peak physical footprint, including compressed memory;
elsewhere it measures peak RSS. Guard exits and OS kills are recorded as failed
or censored attempts and are excluded from runtime fits.
It cannot be combined with the other mode or input-selection flags, or other
percentages. `--dry-run`, `--lopper`, `--output-dir` and resume work as above.
The default results directory is
`experiments/results/runtime_colorectal_up_to_163840_eps1_threads12/` (with the
chosen limit and worker count in its name). It contains `results.csv`, both
internal pruning and complete process times, stage logs, fits, plots, and frozen
executable/input/runner provenance. These are nested crops of one atlas; a fitted
size exponent describes this series rather than independent biological samples.

Without one of the production modes (`--production`, `--paper-immune`, or
`--colorectal-max-points`), runtime selections retain the general benchmark's
historical `all-optimizations` protocol:

```sh
python experiments/benchmark_runtime.py
python experiments/benchmark_runtime.py --families immuno --percentages 0.1 0.25 0.5 1 5 10
python experiments/benchmark_runtime.py --datasets LargeHypoxicRegion LargeHypoxicRegion2 --timeout 3600
```

The default covers synthetic target sizes 20, 40, 80, 160, 320, 640, 1280, 2560,
and **every immune input in the selected manifest**, including both large hypoxic
regions. Supplying `--sizes` restricts the target-size selection; `--datasets`
selects exact names independently of target sizes. An optional `--families`
filter applies to either selection. Dedicated immune/last-point/hypoxic runtime
launchers have been removed.

Defaults: epsilon 1%, 2%, 4%, 8%; 12 workers; 600 seconds per process; 12288 MiB.
Up to three repetitions are taken for successful cases below five seconds; slower
or failed configurations run once. Results under `experiments/results/runtime/`
include raw observations, provenance, runtime tables and resumable configuration
metadata. Input or executable changes create a separate archive.

## I/K generator growth

```sh
# Every supported model, reference sizes 20 through 1280, epsilon 0.5%:
python experiments/benchmark_generator_sizes.py

# Compare geometric clusters, sparse random presentations and connected graphs:
python experiments/benchmark_generator_sizes.py \
  --models gauss_clust graded-bernoulli connected-graph \
  --sizes 20 40 80 160 320 --parameters 2 3 --threads 12

# Every immune input, with no random generation:
python experiments/benchmark_generator_sizes.py --models immuno --all-immune

# A balanced random presentation without a geometric reference:
python experiments/benchmark_generator_sizes.py --models bernoulli fixed-column-weight \
  --presentation-sizes 40 80 --parameters 3 --probability 0.5 --column-weight 3
```

`--models` accepts any subset of the six geometric families plus
`graded-bernoulli`, `bernoulli`, `fixed-column-weight`, and `connected-graph`.
All are selected by default. `--parameters 2 3` applies to generated random and
graph models; geometric presentations retain their two parameters.
`--sizes` (alias `--points`) always means reference point counts.
`--presentation-sizes` means balanced supplied `g+r` and requires only random
presentation models. `--reference-family` defaults to `gauss_clust`.

The graded Bernoulli model matches the reference generator/relation counts exactly
and its nonzero count in expectation: q=reference_nnz/(g*r), with raw entry
probability q*2^d before the grading mask. `--retained-density` overrides q.
Raw Bernoulli and fixed-column-weight models also apply the grading mask after
sampling. Degrees are independent uniform coordinates. Random seeds are
`--seed + 1009*(g+r)`; paired dimensions share their initial coordinate/entry draws.
Each case is one seeded realization, without averaging.

Connected graphs retain cluster grade profiles, randomly rewire a connected
incidence presentation, and add independent uniform vertex marks; an edge receives
the maximum mark of its endpoints. There are exactly two entries per relation.
Both supplied and exact minimal presentation sizes are recorded.

All models share one measurement loop and the dimension-aware production trace
worker. Defaults: epsilon 0.5%, one worker, one hour of awake time per case,
12288 MiB. `--timeout-clock elapsed` includes system sleep. Inputs and binaries are
copied and hashed into a timestamped run beneath `experiments/results/generator_sizes/`.
`results.csv`, `generators.csv`, `steps.csv`, raw logs and observations retain stage
counts/timings and unfinished-phase lower bounds. Peak reduced I/K counts exclude
raw and partially cleaned events and are normalized by supplied `g+r`.

For an explicit 2D Fast I comparison, select `--worker build/pruning_torus_runtime
--parameters 2 --fast-i`; the default dimension-aware worker uses fixed-target I.
`plot_generator_sizes.py --input PATH/results.csv` plots the combined model
schema, including the paper's cluster/connected-graph/torus panels.
Trace parsing lives in `support/runtime.py`; connected-graph input generation
lives in `data/generate_graphs.py`.

After measuring, generate PNG, SVG and PDF plots from the latest top-level CSV:

```sh
python -B experiments/plot_generator_sizes.py \
  --input experiments/results/generator_sizes/results.csv
```

Plots default to the CSV's directory, with basename `generator_sizes_loglog`.
Use the timestamped run's `results.csv` to plot an earlier run instead.

## End/quotient measurements

```sh
# Dimension tables for selected families and sizes:
python experiments/benchmark_end_quotient.py --families torus_gauss immuno \
  --sizes 320 640 1280 --output table

# Epsilon curves rather than tables:
python experiments/benchmark_end_quotient.py --families gauss_clust --sizes 320 \
  --epsilon-range 0 5 0.1 --x-axis epsilon --output graph

# Reduction funnel, including composition generators and actual I/K restrictions:
python experiments/benchmark_end_quotient.py --measure pipeline --families torus_gauss \
  --sizes 1280 --percentages 0.1 1 --time-steps --output both

# Compare explicit and direct quotient construction:
python experiments/benchmark_end_quotient.py --measure methods --families torus_gauss \
  --sizes 20 40 80 --output both

# Replot existing CSV without starting any workers:
python experiments/benchmark_end_quotient.py --plot-only --x-axis epsilon \
  --output-dir experiments/results/end_quotient
```

`--measure dimensions` (default) records dim End_0, dim End_(2 epsilon), and dim Q.
`--measure pipeline` also records left/right generating families and per-pass I/K
restriction counts; `--generators-only` stops before restrictions and `--time-steps`
records their individual timings. Existing composition controls remain available.
`--measure methods` compares the explicit and `end-d-0` quotient routes in fresh
processes, checks their dimensions, and records timing/memory and speedups. It takes
up to three alternating-order pairs, stopping after the first slow or failed pair.

All six geometric families are selectable. Defaults are torus, clusters and
immune cells at target sizes 320, 640, 1280 and epsilon 0.5%, 1%, 2%.
`--all-immune` includes every immune input for dimensions/pipeline measurements;
`--input` accepts a single SCC for those modes. `--epsilon-range START STOP STEP`
includes STOP when it lies on the grid, replacing `--percentages`.

`--output table|graph|both` selects LaTeX tables and/or PNG/SVG/PDF graphs. Raw CSV
and observations are always saved. `--x-axis size|epsilon` selects the plot axis;
failed/unfinished measurements remain in CSV but are omitted from measured curves.
`--plot-only` works from existing `results.csv` without loading a worker or manifest.

Results default to `experiments/results/end_quotient/`, with distinct timestamped logs and
settings for each run. Limits are 600 seconds per process and 12288 MiB. The default
worker is `build/hom_reduction_benchmark` for dimensions/pipeline or
`build/end_quotient_benchmark` for methods; `--worker` overrides it.
Use a distinct `--output-dir` for each measurement mode or sweep to keep their
top-level tables and plots separate. When replotting, select that same directory
and `--measure` mode; outputs are `results.tex` and/or `results.{png,svg,pdf}`.
The former separate size, curve, and funnel commands have been removed.

## Optimization comparisons and diagnostics

The paper rerun measures **+ Thm32, + QDir, + PSolve, + Reuse, + Nilp,
+ E0O, + Rest, + IFast, + Parallel**, plus a baseline. Reuse means ITargetReuse
(`--i-target-reuse`). All configurations through IFast use **one worker globally**.
The last configuration retains all steps through Rest, disables IFast, and uses
**12 workers globally**, including independent I/K groups. Its table entry is
`T_IFast / T_Parallel`, matching the preceding-column convention and documenting
the replacement of IFast in the caption.

Run from the repository root:

```sh
python experiments/benchmark_optimizations.py --dry-run
python -u experiments/benchmark_optimizations.py
```

Defaults select the original Gaussian torus H1 inputs: sizes 160, 320, 640;
seeds 1, 2, 3; epsilon 0.1% and 1% of each bounding-box side. This gives **180
configurations** before repeats. Cases taking at most 5 seconds on their first
measurement receive up to three repetitions; longer cases receive one. Each
measurement has an **8-hour process deadline** (`--timeout 28800`), not an
8-hour limit for the full experiment. `--threads` affects only the final step.

The paper protocol uses **eight concurrent single-worker input/epsilon cases**
(`--serial-jobs 8`, the default). Each case runs its baseline and eight serial
algorithm configurations, including repeats. Only after every serial case has
finished does the runner start the final Parallel configurations, **one at a time
with 12 workers**. `--serial-jobs 1` selects isolated serial measurements instead.
The scheduling setting and per-measurement start/finish times are recorded;
the paper caption states that serial cases were measured concurrently. Shared
cache, memory and power effects can influence these timings. No CPU pinning is
claimed. Interrupting the runner stops its active workers; completed observations
are preserved and interrupted measurements are retried on resume.

Unlisted settings stay fixed: IPreInt, KBatch, KFilter, IReduceBatch and BudgetScale
on; K selection auto; the optimised Hom algorithm; sampled nilpotent products and
broad orbit search off with zero rounds. ParallelHomB is explicitly off; the
chosen A-1/2 solver uses the global worker count, including its parallel local
reductions and system assembly. The protocol is `lopper-paper-table-v3`;
historical data are not mixed into this rerun.

Results go to `experiments/results/optimizations_serial_paper/`. The directory
contains a frozen worker executable, input/executable hashes, explicit settings,
raw observations and a complete profile log for each measurement. Repeating the
same command resumes matching results. The paper fragment is
`optimization_step_impact_table.tex`, with raw factors in `step_factors.csv`.
Factors use equal-weight means of seed medians; missing or failed seeds never
silently disappear from an average. Existing percentage reports are also retained.

Use the [current explanation](../explanations/benchmark_optimizations.pdf) for names,
defaults and mathematical details. The review snapshot has no Git history or local historical result archives.

### Single-input optimization comparison

To run the same named optimization sequence for one prepared input:

```sh
python -u -B experiments/benchmark_optimization_case.py \
  --dataset torus_gauss_640_1 --percentage 0.5 --threads 12 \
  --output-dir experiments/results/optimization_torus640_eps0_5_threads12
```

This runs serial configurations with one worker and the final Parallel
configuration with 12 workers. Defaults are a 1800-second deadline per process,
12288 MiB, and up to three repetitions for cases whose first pruning time is at
most five seconds. `--manifest` and `--lopper` select other prepared inputs and
an executable. Matching results resume; changed settings require a fresh
directory. Outputs include `readable_results.csv`, raw observations, logs and
`benchmark_results.tex` (also PDF when `latexmk` is available).

## Regression checks

Small regression checks (no full benchmark sweep):

```sh
MPLBACKEND=Agg python -B -m experiments.support.check_data
MPLBACKEND=Agg python -B -m experiments.support.check_hypoxic_subsamples
python -B -m experiments.support.check_harvard_crops
MPLBACKEND=Agg python -B -m experiments.support.check_consolidated_experiments
python -B -m experiments.support.check_generator_sizes
MPLBACKEND=Agg python -B -m experiments.support.check_generator_size_plot
python -B -m experiments.support.check_end_quotient_benchmark
python -B -m experiments.support.check_paper_benchmarks
MPLBACKEND=Agg python -B -m experiments.support.check_immune_runtime
```
