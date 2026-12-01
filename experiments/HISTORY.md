# Historical experiment protocols

These notes preserve the experiment documentation from before the entry-point
consolidation. Script names and defaults below describe those historical versions;
use [README.md](README.md) for current commands. Existing result archives and frozen
source snapshots retain their original identities and measurements.

# lopper experiments

The current optimization benchmark varies exactly **Thm32, QDirect, ProjSolve,
IPreInt, Nilpotent, E0Orbit, Restrict, IFast and Parallelise**, plus a baseline.

```sh
python3 experiments/benchmark_optimization_case.py --dataset torus_gauss_640_1 \
  --percentage 0.5 --threads 12 --lopper build/lopper
python3 experiments/benchmark_optimizations.py
```

The eight algorithm switches accumulate serially through IFast. Parallelise
compares separately with Restrict using a fixed I target and the requested
workers. Other optimizations retain fixed production settings; sampled
nilpotent products and broad orbit search stay off with zero rounds.
The protocol is `lopper-named-steps-v1`. A new executable or protocol needs a
fresh results directory; matching interrupted runs resume. Input and binary
hashes, explicit settings, failures and raw observations are preserved.

Use the [single current explanation](../output/pdf/lopper_optimizations.pdf)
for current names, defaults and mathematical details. Old spellings remain CLI
aliases. The notes below describe other experiments and **historical optimization
protocols**; their additional optimization rows are not part of the current
benchmark, and their measurements are not reused under new labels.

# Experiments

## Large synthetic 3D point sets (through 102,400 points)

`generate_data.py` now defaults to sizes 20, 40, 80, 160, 320, 640, 1280,
2560, 5120, 10240, 20480, 40960, 81920 and **102400**. Existing benchmark
size selections and archived inputs keep their original definitions.
The new `gauss_clust5` family preserves the original three-cluster
`gauss_clust` family and all existing family RNG seeds.

Generate the two families into their own experiment bundle, then plot the
largest cloud from each (all 102,400 points are included):

```sh
python experiments/generate_data.py --families torus_gauss gauss_clust5 --seeds 42 \
  --pointsets-only --output-dir experiments/data/large_synthetic_3d_seed42
python experiments/plot_pointsets.py --pointsets-only --largest-only \
  --data-dir experiments/data/large_synthetic_3d_seed42
```

The torus has major/minor radii 2 and 1, area-uniform sampling, Gaussian
coordinate noise with sigma 0.27, and clipped Cauchy displacements on 3% of
points (scale 0.6, displacement magnitude at most 1.8). Five Gaussian clusters
in R3 have mixture weights 0.25, 0.225, 0.20, 0.175 and 0.15, isotropic
standard deviations 0.6, 0.8, 0.5, 0.65 and 0.55, and randomized centers whose
three-sigma core balls are disjoint. Clipped Cauchy displacements affect 5%
of their points (scale 2, magnitude at most 6). Outliers displace existing
points, so the requested count includes them. Different sizes are independent
samples, not nested subsamples.

Files retain the standard `x y z codensity` format: coordinates are translated
and isotropically scaled to maximum range one, and codensity is negative
min-max normalized Gaussian KDE including self-contributions. Clusters use
bandwidth 0.2 in original units. Tori select among the same 25 bandwidths from
0.1 to 2.0; through 4096 points this uses the full leave-one-out score, and
above that it averages 1024 deterministic query points, each using all other
points as references. This bounds bandwidth-search work by O(25 × 1024 × n).

Automatic KDE evaluation remains exact through 4096 points and uses
scikit-learn's Gaussian ball-tree estimator above that, with zero absolute
tolerance and relative density tolerance 1e-6. Large generation therefore
requires scikit-learn as well as NumPy; plotting needs Matplotlib. Use the
Python environment with these installed (`python` in this workspace).
`--kde-method exact` retains pairwise evaluation when explicitly requested.
The manifest records the method, tolerance, bandwidth, query count, seed,
normalization and file hash. `--pointsets-only` records `pointset_only` status
and skips Function-Delaunay. Omit that flag later to generate the default
H1 torus and H0 cluster presentations from the same deterministic clouds.
The plots and HTML gallery are under the bundle's `pictures/` directory.

## Immune runtime sweep with current production defaults

[`benchmark_immuno_runtime.py`](benchmark_immuno_runtime.py) runs prepared immune
presentations through target size **2560**, excluding both large hypoxic regions
unless selected explicitly with `--datasets`. The eight whole clouds have
20, 41, 80, 160, 320, 640, 1281 and **2552 actual points**. The 2560-target example
is `T_B_ROI_1_locations_CD8`, not either hypoxic region. Region 1 has 15724 points;
Region 2 has 21124 points.
Each input runs once at **0.25%, 0.5% and 1% epsilon**, using the actual production
executable with no algorithm overrides. Fixed-target I, parallel I/K groups,
Hom A-1/2, compact columns and the production composition policies are retained.
Only epsilon and resource controls are supplied: **12 workers, 3600 elapsed
seconds per process, and 20480 MiB (20 GiB)**. This memory limit was selected
for the 24 GiB M4 Pro, leaving 4 GiB for the operating system.

```sh
cmake --build build --target lopper -j 12
caffeinate -i python -B experiments/benchmark_immuno_runtime.py
```

The launcher waits for existing pruning/compiler jobs and other processes using
at least 50% CPU to finish, requiring two quiet snapshots 15 seconds apart before
each case. It does not stop any other process. `queue_status.json` identifies
blockers; `active.json` identifies the running case. A process using one full
CPU core is reported as 100% on macOS. `--no-wait-for-idle` explicitly disables
this isolation gate. NumPy is not required; plotting needs Matplotlib.

Results are under `results/immuno_runtime_to2560/` by default.
`run.json` pins settings, input hashes and the copied executable's hash;
`observations.jsonl` is flushed after each case. Matching runs resume without
repeating observations, including failed runs. `results.csv`, `report.txt`,
`fits.csv`, `fits.json` and `runtime_loglog.{png,svg,pdf}` refresh after every
observation. `completed.json` indicates that all cases have finished.

The graph has one line per epsilon, logarithmic axes, input
**n = generators + relations**, and internal pruning time in seconds (including
Hom and final minimization, excluding input loading/output). Each empirical
exponent c is the least-squares slope of log(time) against log(n), with equal
weight per completed positive runtime; A and R-squared are also recorded.
Failed and timed-out cases are excluded from fitting. Hollow triangles show
the one-hour **process** deadline, not a measured pruning time. Missing large
cases can bias the fitted exponent downward. These estimates compare different
pointsets and are not asymptotic complexity guarantees; small cases include
fixed overhead. Explicitly selected large regions use a different KDE construction.

The earlier `results/immuno_runtime_current_2026-11-28/` archive is historical:
it included both large regions. Its raw measurements and plots are preserved.

The fresh **30 November epsilon repeat** is in
`results/immuno_epsilon_repeat_to2552_threads10_2026-11-30/`. It contains 48 new
cases: all eight small immune inputs at **0.1%, 0.25%, 0.5%, 1%, 5% and 10%**,
one process per case, uniformly using **10 workers** and a **20480 MiB** memory
guard. The pinned inputs and executable match the earlier immune measurements;
the current build is different and is not substituted into this comparison.
`run_and_report.py` waits for other compute jobs before starting one shared
ten-hour elapsed deadline; there is no individual timeout. Queue waiting is
outside that deadline. `queue_status.json` and `benchmark.log` show its state.
The basic `runtimes_by_epsilon.tex` table has one row per epsilon and one column
per point count, and `runtime_all_epsilons_clean.{png,svg,pdf}` uses log axes,
`n [#Points]`, `time (s)`, and fitted power laws in the legend. These refresh
after each case. Complete raw profiles, CSV and fit summaries are in
`measurement/`; root `completed.json` is written only after all 48 cases finish.
`check_plan.py` checks the queue and all six report columns using synthetic
observations and never starts a benchmark worker.

### A single 0.1% final measurement (prepared, not launched)

[`benchmark_immuno_last_point.py`](benchmark_immuno_last_point.py) prepares exactly
one new measurement at **0.1% epsilon**, with the same frozen production executable
as the historical sweep, 12 workers, a one-hour elapsed deadline and 20 GiB.
It reads and hash-checks the shared-manifest SCC, matching the input used by the
other experiments; it does not regenerate or subsample a point cloud.

Preview the plan without starting any process or creating result files:

```sh
python -B experiments/benchmark_immuno_last_point.py --dry-run
```

When explicitly launched later, the default selects the 2560-target example
(2552 actual points). Region 1 is a different, explicit choice:

```sh
# Launch only after the other experiment finishes:
caffeinate -i python -B experiments/benchmark_immuno_last_point.py
# Alternative input, only if Region 1 is intended:
caffeinate -i python -B experiments/benchmark_immuno_last_point.py --dataset LargeHypoxicRegion
```

The launcher retains the idle-process gate. New results go into
`results/immuno_last_point_DATASET_eps0p1/measurement/`. The parent directory
contains the updated PNG/SVG/PDF graph, CSV, empirical fits and provenance.
The combined graph uses the original 24 successful small-cloud measurements
and the one new observation. Both old hypoxic series are removed; when explicitly
selected, only the new Region 1 0.1% observation is added. Region 2 is never added.
The 0.1% value is a separately labelled final marker, not joined to a curve at
another epsilon. A single 0.1% observation cannot estimate its own exponent.
Use `--threads 10 --no-wait-for-idle` only when deliberately running alongside
another experiment. The measurement settings and combined figure identify the
new worker count and the shared-machine condition; the original curves retain
their recorded 12-worker settings.

The no-benchmark regression check (synthetic inputs, guarded process creation,
temporary plots) is `python -B -m experiments.support.check_immuno_last_point`.

For a small real-worker check of defaults, fit/censoring, idle gating, distinct
logs, plots and resume:

```sh
MPLBACKEND=Agg python -B -m experiments.support.check_immuno_runtime
```

## Random graded modules (two and three parameters)

[`benchmark_random_generator_sizes.py`](benchmark_random_generator_sizes.py)
generates random presentations using Persistence-Algebra's
[`random_module`](../../Persistence-Algebra/docs/random-presentations.md) and
runs the same production module-pruning path in two and three parameters.
The default `graded-bernoulli` model matches the reference presentation's
nonzero count **in expectation**, using independent raw Bernoulli(q*2^d)
entries with q=reference_nnz/(g*r). The Gaussian-cluster H0 reference has
exactly two nonzeros per relation: reference_nnz=2r, hence q=2/g and
E[nnz]=2r in every dimension. This is linear in r rather than quadratic in
the matrix dimensions. All 24 archived cluster presentations (three samples
at 20 through 2560 points) have exactly two entries in every relation column;
this is the edge-boundary form of these H0 presentations, not a fitted
power law. Random column weights fluctuate and need not equal two. Generator
and relation degree coordinates are independent uniform draws in [0,1), and
an entry survives only when its generator degree is coordinatewise below its
relation degree. This is a random presentation model, not a uniform distribution
on isomorphism classes. Empty/redundant relations are retained, and the input is
not minimized. The normalization n is the **supplied** generators + relations.

By default, g and r match Gaussian-cluster H0 sample 1 **exactly**, reading and
hash-checking its SCC against the shared manifest at point counts p=20, 40,
80, 160, 320, 640, 1280. These are (g,r)=(20,28), (40,51), (80,113),
(160,220), (320,452), (640,856), (1280,1629); n ranges from 48 to 2909.
p is the reference cloud's point count, not a size of the random module.
Each size has one seeded sample per dimension: seed = 42 + 1009*n.
The dimensions share entry uniform draws and first two coordinate axes;
the Bernoulli thresholds differ, so the masked matrices are not nested. There
are no repetitions or error bars. The shift uses 0.5% of each observed
bounding-box side, and the algorithm iterates with 2*epsilon. Each fresh worker
has a one-hour timeout, a 12 GiB memory guard, and the automatic thread budget.
I uses the fixed target per pass, and both dimensions use the same newly built
worker with production defaults. The v4 worker uses the native R2 matrix path
in two parameters and coordinate matrices in three, and records the effective
Hom algorithm, compact storage, parallel I/K switches, direct quotient,
restriction/reduction optimizations and seed scaling in every trace/CSV.

```sh
cmake -S ../Persistence-Algebra -B ../Persistence-Algebra/build
cmake --build ../Persistence-Algebra/build --target random_module random_presentation_test -j 2
ctest --test-dir ../Persistence-Algebra/build -R '^random_presentation_test$' --output-on-failure
cmake -S . -B build-random-generators -DPRUNING_WITH_AIDA=OFF -DBUILD_TESTING=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build-random-generators --target pruning_random_runtime -j 2
python experiments/benchmark_random_generator_sizes.py
MPLBACKEND=Agg python experiments/plot_random_generator_sizes.py
```

The timestamped directory under `results/random_generator_sizes` archives
generated SCC inputs, frozen generator/worker executables, their hashes, full
sampling settings, raw traces, `results.csv`, `generators.csv`, and `steps.csv`. The parent
directory contains the latest CSV copies. To regenerate an archived figure,
pass its `results.csv` to the plotter with `--input`. Both axes are logarithmic;
the y-values are peak **reduced** I/K generator counts divided by n, in percent.
The reduced peak excludes raw and partially cleaned (`cleaned`) events;
these still contribute to the separate stored-generator peak in the CSV.
Curves connect every observed positive peak, including measurements from
timeouts and memory exits; upward arrows indicate lower bounds from unfinished
phases. Runs without phase counts get grey crosses. Zero counts are
omitted from the log axis. The CSV distinguishes all these
cases and preserves the exact counts and runtimes.

The worker flushes start/end events for End_0, shifted Hom quotient,
composition selection, and map-family preparation, as well as the outer basis,
I/K and total stages. `interrupted_stage` identifies the innermost unfinished
stage. For an unfinished preparation stage, its `*_seconds` is elapsed time
observed at termination (a lower bound), and `*_complete` is false. Nested stage
times must not be added. The previous aggregate-only logs cannot retrospectively
locate a timeout within the basis stage; replay the archived SCC with the new
worker to investigate it.

The default deadline is one hour of **awake elapsed time**, excluding system
sleep, as in the original launcher. Worker traces and `pruning_seconds` now use
that same clock. `wall_seconds` and `pruning_wall_seconds` include sleep;
`awake_seconds`, `suspension_seconds`, and `timing_interrupted` record the
difference. `budget_seconds` uses the selected deadline clock. Use
`--timeout-clock elapsed` for a wall deadline, using CLOCK_BOOTTIME where
available or CLOCK_MONOTONIC (which includes sleep on macOS). A sleeping host
can only enforce an expired wall deadline when it resumes. The older v1/v2
worker's C++ timers included sleep even though its launcher budget excluded it;
use the v3 worker for consistent per-stage timings. Screen flagged samples when
strictly uninterrupted performance measurements are needed. Production progress
messages on stderr still use wall time; use the structured trace/CSV for awake
stage timings.

Choose `--retained-density Q` to override sparse matching with a fixed density
(Q <= 1/8 for d=2,3). This is an explicit dense alternative, not the default.
`--points 80 160` selects reference sizes; `--reference-family torus_gauss`
switches to the torus H1 reference and matches its measured nonzeros at each
size, without assuming a fitted asymptotic law. Legacy `--torus-points` and
`--compare-torus` also select that family.
To compare actual 2D Gaussian clusters with matched 3D random presentations:

```sh
cmake --build build-random-generators --target pruning_random_runtime -j 2
caffeinate -i python -B experiments/benchmark_random_generator_sizes.py \
  --points 20 40 80 160 320 640 1280 --parameters 3 --compare-reference --threads 12 \
  --timeout 3600 --timeout-clock awake \
  --output-dir experiments/results/clusters_vs_random_sparse_2026-11-27
```

The seven cluster inputs are copied and hash-checked, then all geometric cases
run before the random cases. They have identical g/r counts and matched expected
nonzeros at each reference size; actual nonzeros and algebraic difficulty vary.
Use the same plotter on the resulting CSV for cluster/3D-random panels.
For a 2D random comparison with already computed clusters, use `--parameters 2`
without `--compare-reference`, and pass the frozen `--generator` and `--worker`
from the cluster archive. Combine the seven existing `model=gauss_clust` rows
with the seven new random rows in a separate comparison CSV. The plotter groups
by both model and parameter count, so two 2D models occupy separate panels.
The original balanced sweep remains available with
`--sizes 40 80 160 320 640 1280 2560 5120 10240 --model bernoulli --probability 0.5`.
Choose `--model fixed-column-weight --column-weight 8` for independent uniform
8-subsets in each raw column. The raw Bernoulli and fixed-weight alternatives
have dimension-dependent retained densities. Masking follows sampling in every
model. For a short check, use
`--sizes 40 --retained-density 0.05 --timeout 120 --output-dir /tmp/random-generator-check`.
The plot/metadata regression check is
`MPLBACKEND=Agg python -m experiments.support.check_random_generator_sizes`.

[`investigate_cluster_structure.py`](investigate_cluster_structure.py) audits the
archived cluster/2D-random comparison and runs controlled perturbations with the
same frozen worker. It checks GF2 eventual ranks, zero and singleton relations,
isolated/vanishing generators, exact minimal relation counts, and optionally
nonzero elementary endomorphism lifts (their classes need not be independent).
Controls move random births to scale zero, replace cluster coefficients while
retaining grades, rewire a connected two-entry graph, permute scale values, or
monotonically uniformize either coordinate. A homogeneous change of basis
also exposes the cluster's augmentation summand without changing its module.
Coordinate uniformization preserves the order but changes the additive shift;
it is therefore a control for spacing, not a shift-preserving isomorphism.

```sh
python experiments/investigate_cluster_structure.py --self-check
python experiments/investigate_cluster_structure.py --points 160 320 640 --timeout 120
python experiments/investigate_cluster_structure.py --controls --elementary-audit
```

Each control uses one seed and a short diagnostic awake-time budget. Its CSV
reports both supplied n and minimal n; unfinished phases are lower bounds.
The experiment's natural vertex basis has no zero-degree presentation entries,
so g is already minimal and the relation audit determines the minimal n.
These controls compare structure and generator counts. Some diagnostic jobs
were run concurrently, so their runtimes are not isolated speed benchmarks.

### Connected random graph modules in three parameters

[`benchmark_graph_generator_sizes.py`](benchmark_graph_generator_sizes.py)
extends the successful connected-rewiring control. It retains the cluster
sample-1 vertex and edge grades in scale/density, with vertex scale zero.
Each vertex of the birth tree is randomly attached to an earlier eligible
vertex, and remaining edges get uniformly sampled eligible endpoint pairs.
The RNG stream reproduces the archived 160/320/640-point 2D controls exactly;
their input hashes are checked before lifting.

For every added parameter, assign independent uniform [0,1) marks to vertices
and give each edge the maximum mark of its endpoints. Thus every relation
still has exactly two entries, nnz=2r, all incidence entries are graded, and
the final graph is connected. At a sufficiently large third coordinate, the
3D module restricts to exactly the paired 2D graph module. This is a random
graph model conditional on empirical cluster grade profiles; the added
coordinate is a random vertex function, not another estimated density.
`add_graph_parameters(data, dimension, seed)` in the investigation script can
add further vertex parameters using the same rule, and its SCC reader/writer
now supports arbitrary dimensions of at least two.

```sh
python experiments/investigate_cluster_structure.py --self-check
caffeinate -i python -B experiments/benchmark_graph_generator_sizes.py \
  --points 20 40 80 160 320 640 1280 --parameters 3 --timeout 3600 --threads 12 \
  --output-dir experiments/results/connected_graph_3d_2026-11-27
```

The default worker is the frozen v5 worker from the cluster comparison, so
effective optimizations match earlier measurements. The serial sweep uses
0.5% epsilon per observed axis, one hour of awake time per case and 12 GiB.
It archives paired 2D/3D SCCs, seeds, source/binary hashes, raw generator
traces, preparation stage traces and summary CSVs. It records both supplied
n=g+r and exact minimal n, since rewiring can make relations redundant.
Peak I/K percentages use supplied n; the CSV also includes minimal-n ratios.
The existing plotter recognizes `model=connected-graph` and supports combining
the new results with the archived cluster rows without rerunning clusters.

The paper figure in `results/generator_sizes_paper_2026-11-27` combines Gaussian
clusters H0 (2D), connected random graph H0 modules (3D), and Gaussian torus H1
(2D), in that order. All seven point counts, 20 through 1280, are included.
It uses minimal n for the random graph, matching the normalization of the
geometric presentations. `plot_data.csv` contains every plotted value and
its source archive; `provenance.json` records source hashes and identifies
the three unfinished phase measurements. Torus sizes 20-160 use the original
measurements, and sizes 320-1280 use the later rerun. Each archive retains its
historical worker configuration. `caption.txt` provides a suggested caption.
The figure has no bottom caption; its horizontal y-axis description sits above
the left axis, and the I/K legend is inside the middle panel at the upper left.
The PNG, SVG and vector PDF can be regenerated without running any benchmarks:

```sh
MPLBACKEND=Agg python experiments/plot_random_generator_sizes.py \
  --input experiments/results/generator_sizes_paper_2026-11-27/plot_data.csv \
  --output-dir experiments/results/generator_sizes_paper_2026-11-27 \
  --output-name generator_sizes_three_panel
```

## Run

Run commands from the repository root. Requirements:

- Python 3.9+ and NumPy (`python3 -m pip install numpy`).
- CMake 3.28+, a C++17 compiler and Boost (timer, graph, chrono).
- Sibling checkouts: `../Persistence-Algebra`, `../AIDA` and
  `../function_delaunay` (with CGAL, Eigen and GUDHI installed).
- For immune inputs, the sibling
  [SpatialPatterningOfImmuneCells](https://github.com/MultiparameterTDAHistology/SpatialPatterningOfImmuneCells)
  checkout containing `1.5mmRegions/`, `LargeHypoxicRegion.csv` and
  `LargeHypoxicRegion2.csv`.

Build once:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DGRLINA_USE_COMPACT_COLUMNS=ON
cmake --build build --target lopper hom_reduction_benchmark -j 2
cmake -S ../function_delaunay -B ../function_delaunay/build -DCMAKE_BUILD_TYPE=Release
cmake --build ../function_delaunay/build --target main -j 2
```

On Apple Silicon, add `-DCMAKE_PREFIX_PATH=/opt/homebrew` to the configure
commands if dependencies are not found.

Prepare the shared inputs, then run the experiments one at a time:

```sh
python3 experiments/generate_data.py
python3 experiments/benchmark_runtime.py
python3 experiments/benchmark_optimizations.py
python3 experiments/benchmark_end_sizes.py --worker build/hom_reduction_benchmark
python3 experiments/end_quotient_size.py --worker build/hom_reduction_benchmark
```

The two complete large hypoxic clouds use Gaussian KDE bandwidth **120 in the
original CSV coordinate units**, retain those spatial coordinates, and store
`-(log(KDE) - min(log(KDE))) / (max(log(KDE)) - min(log(KDE)))` as their density
grade. For Region 1 this reproduces the Skyscraper paper's **35,360 relations
and 25,553 generators**, before grid restriction. The older bandwidth-0.05,
linear-density inputs are a different construction. To regenerate only Region 1
in a separate bundle, leaving archived benchmark inputs intact:

```sh
python3 experiments/generate_data.py --families immuno --datasets LargeHypoxicRegion \
  --output-dir experiments/data/paper_hypoxic_region1
python3 experiments/plot_pointsets.py --data-dir experiments/data/paper_hypoxic_region1
```

To compare nested **5120- and 10240-point samples of Region 1** with the complete
15724-point reference, using the same original coordinates, Gaussian bandwidth
120 and negative normalized log KDE:

```sh
cmake --build build --target experiment_hilbert -j 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python -B experiments/generate_hypoxic_subsamples.py
```

The reproducible seed-42 samples are drawn uniformly without replacement from
the unique source coordinates, with the smaller sample contained in the larger.
KDE is fitted separately to each sampled cloud, includes self-contributions,
and log density is min–max normalized separately in each cloud. Thus the point
sets are nested; their density grades are not restrictions of one fixed field.
All cell types from `LargeHypoxicRegion.csv` are eligible. The reference SCC and
full-cloud grades are copied unchanged and hash-checked against the manifest.

The separate bundle is `data/hypoxic_region1_subsamples_5120_10240_seed42/`.
It contains the two new minimal H1 presentations, point sets, sampled indices,
the full reference, input/executable hashes, `manifest.csv`, `settings.json`,
`modules.json`, and exact sampled Hilbert grids in compressed NPZ files.
`hilbert_comparison_full.png` and `hilbert_comparison_zoom.png` (also SVG)
show all three modules on shared axes and a common logarithmic dimension colour
scale; white denotes zero. The zoom uses radius 0–400 in original units.
All panels use 1000 × 700 exact dimension queries from complete projective
resolutions; features narrower than the sample spacing can be missed.
This generates modules and Hilbert functions; it does not run pruning.

To add pruning measurements for **all three Region 1 modules at 0.1%** to the
existing immune runtime graph:

```sh
python -B experiments/benchmark_hypoxic_runtime.py
```

This uses the same frozen production executable as the earlier measurements,
10 workers, and a 20480 MiB memory guard. The 5120-, 10240- and 15724-point
modules run sequentially, smallest first, with **one shared 36000-second
elapsed deadline** and no individual process timeout. Input loading and report
updates consume that same budget. `measurement/budget.json` records the absolute
deadline; resuming never grants another ten hours. A module may consume all
remaining time, leaving later modules unrun. The wrapper starts immediately;
check competing workloads before launching it.

The default dated results directory is
`results/hypoxic_runtime_eps0p1_total10h_2026-11-29/`. Its combined graph and
tables retain the previous 25 successful measurements and update after every
new case. `total_timeout` marks the active process stopped at the shared
deadline; `not_run_total_budget` identifies a module that could not start.
Neither contributes a runtime to the exponent estimate. The original three
epsilon curves used 12 workers; the 0.1% curve uses 10. The earlier 2552-point
0.1% measurement shared the machine with another job, and its density
construction differs from the Region 1 log-KDE modules. These differences are
recorded in the reports and provenance.

Check the shared deadline and resume behaviour with
`python -B -m experiments.support.check_hypoxic_runtime`; this uses only
short sleeping workers, never the real benchmark modules.

The renderer additionally accepts
`INPUT OUTPUT_PNG X_LABEL Y_LABEL RADIUS_MAX GRID_JSON` for a chosen radius
extent and raw grid export. Its original two- and four-argument forms remain
available. Check sampling, grid values against a known rectangular module,
legacy rendering and comparison layout with
`python -B -m experiments.support.check_hypoxic_subsamples`.

For the **independent-stage optimisation comparison on the 640-point Gaussian
torus H1 at 0.5% epsilon** (sample 1, RNG seed 42), the runner is
`experiments/benchmark_optimization_case.py`. It is prepared for a future run;
updating the code and documentation does not launch it.

The 14 core steps are Full End → Quot → Direct Q → Proj → Reuse → Amort →
K filter → Nilpotent certificates → Structured action generators → Nilpotent
products (8 rounds) → Broad action generators (12 attempts) → Adaptive → Fast I → Parallelism.
The positive-round steps measure opt-in algorithms; production defaults keep
both round counts zero. Algorithm steps use one worker; the final
**+ Parallelism** step enables the requested worker count (default 12) across
all compatible paths. The full suite has **29 configurations**, including
a fixed-target global parallelism control, each algorithm independently off, structured action alone,
certificates with structured action, broad action alone, and composition off.
All preparation, including End_0, is included. Profiles show actual search
attempts and retained seeds. The `global-parallelism-v1` protocol uses a
fresh output directory and refuses to inherit the older grouped runs.

To add just the missing **certificates-only** column to the completed
28 November grouped experiment, run from the repository root:

```sh
python3 experiments/backfill_nilpotent_certificates.py --dry-run
python3 experiments/backfill_nilpotent_certificates.py
```

The default source is `results/optimizations-20261128T105247048719Z` (relative
to `experiments/`). Pass a different saved run as the positional argument;
`--pruning` and `--output-dir` override the executable and destination.
The source observations select the exact pointset/seed/epsilon cases, including
historical timeouts. Input hashes are checked before timing any case. The runner
replays raw epsilon vectors, historical composition budgets, thread count, Hom
algorithm, process/memory limits and repetition policy. All improvements through
K filter and direct certificates are on; structured action, sampled nilpotent
products, broad action, Adaptive, Fast I, parallel I/K groups and amortized I
reductions are off. Both optional round counts stay zero.

Results go to a separate sibling directory ending in `-certificates-only`.
`observations.jsonl` and `logs/` retain new measurements; `summary.csv` contains
their per-seed medians. `comparison.csv` shows the historical K-filter and
combined Nilpotent references alongside each new certificate-only median.
`missing_column.csv` averages seed medians equally, matching the old table's
convention, and reports the two sequential speedups. Failed or pending seeds
are not omitted; a historical timeout has no numeric improvement.
The saved executable and source/input hashes identify provenance. Different
historical/new executable hashes are explicitly labelled `different_executables`
in both comparison tables; those ratios also include any build/code differences.
This retains the old combined stage's meaning, including its historical skip
policy, rather than claiming to measure today's structured-action policy.
The source files are never changed. Re-running resumes only unfinished
repetitions with identical settings. Check the backfill with
`python3 -B -m experiments.support.check_certificate_backfill`.

The **30 November 2026 backfill is complete**: all 18 cases and 30 observations
succeeded. The completed historical [runtime table](results/optimizations-20261128T105247048719Z-certificates-only/table.csv),
[cumulative speedups](results/optimizations-20261128T105247048719Z-certificates-only/speedups.csv),
and [incremental speedups](results/optimizations-20261128T105247048719Z-certificates-only/step_speedups.csv)
insert certificates only before the original combined Nilpotent column. The
[readable report](../output/pdf/completed_optimization_table.pdf) labels that
original column **+ Structured (old)**. Original timings and timeouts are retained;
the incremental combined-stage ratio now uses certificates only as its predecessor.
Both executable hashes and source checks are recorded in
`results/optimizations-20261128T105247048719Z-certificates-only/completed_table_provenance.json`.
The [step-impact report](../output/pdf/optimization_step_impact.pdf) puts incremental
speedup factors first, emphasizes gains of at least 2x, and mutes changes within
5% of 1x. It uses **+ Name** headings for each added optimization. Its
[standalone LaTeX](../output/latex/optimization_step_impact.tex) and
[table fragment](../output/latex/optimization_step_impact_table.tex) retain the
cross-build qualification and identify the zero-attempt Orbit control.
All columns use 12 workers with parallel I/K grouping off. Hom/quotient work
can still use multiple workers, and the I and K phases can overlap. This table
does not measure the gain from a fully serial execution to a parallel execution.

The requested **eight-hour 640-point, 1% timeout replay** is queued in
`results/optimizations_torus640_eps1_reverse_8h_2026-11-30/`, behind the active
immune epsilon benchmark. Its single 28800-second clock starts after the queue
clears; no 1800-second per-process cutoff applies. It runs all three saved seeds
at + Orbit, then removes steps successively through Full End, repeating passes
until the shared deadline. The archived executables, exact epsilon vectors,
inputs, 12-worker setting and disabled grouping flags are frozen. This measures
the historical configuration, including its existing parallel preparation and
I/K phase overlap, rather than the new global-parallelism policy.
`status.json` and `benchmark.log` show progress; raw attempts and per-case logs
are retained. New CSV/LaTeX tables refresh after each attempt, and
`updated_historical_table.csv` fills successful replays without changing the
source data. The deadline persists across restarts. Check the runner with
`python3 -B -m experiments.support.check_optimization_timeout_replay`.

The historical grouped protocol is retained below for interpreting archived
results; its continuation commands do not apply to the new protocol.

The original twelve-case run remains under
`results/optimizations_torus640_eps0p5_current_2026-11-26/`. The extension is
`results/optimizations_torus640_eps0p5_controls_2026-11-27/`. It waits for the
original run to finish, imports all its observations, then runs only the
sixteen missing cases with the **same frozen executable and input**:

```sh
python3 experiments/benchmark_optimization_case.py \
  --extend-from experiments/results/optimizations_torus640_eps0p5_current_2026-11-26/results \
  --output-dir experiments/results/optimizations_torus640_eps0p5_controls_2026-11-27/results
```

Both dated jobs preserve source snapshots, hashes, detached `caffeinate -i`
launchers and `benchmark.log`. The extension's `results/queued.json` identifies
its dependency. Its live `results/benchmark_results.pdf` contains all 28
rows and explains which reference each uses; it labels the initial inherited
preview while waiting. `readable_results.csv` retains the same comparisons.
Full profiles are under `results/logs/`; imported rows point to original logs.
`completed.json` appears only after all cases/repeats finish. Interrupted runs
resume without repeating saved measurements. `--core-only` selects just the
original twelve cases for historical replay or checks.
Run `python3 -B -m experiments.support.check_optimization_case` for the small
real-worker check of all 28 controls, inheritance, I/K compatibility, logs,
timing, readable PDFs and resume.

To profile only the **1280-point Gaussian torus H1** (sample 1, RNG seed 42),
using the runtime benchmark's all-optimizations path with larger torus search budgets:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DGRLINA_USE_COMPACT_COLUMNS=ON
cmake --build build --target pruning_torus_runtime -j 2
python3 experiments/benchmark_torus_runtime.py
```

This uses the production pruning entry point, including fast I, the direct
single-solve quotient, compact columns and automatic worker detection. It
reuses the manifest's presentation without generating inputs. Defaults are
1%, 2%, 4% and 8% epsilon, one fresh process per epsilon, an 1800-second deadline
and a 12288 MiB memory limit. For one measurement:

```sh
python3 experiments/benchmark_torus_runtime.py --percentages 1 --timeout 1800
```

Use `--threads 1` for serial measurements or `--threads N` for a chosen worker
budget; `--repeats N` retains each repetition separately. The default is one worker with J fixed per pass. With multiple workers,
compatible groups of homomorphisms run concurrently, then their results are intersected. With a 12-thread budget, I and K initially receive 6 workers each. When
either finishes, the other can use all 12 at its next parallel batch. An already
running batch keeps its original allocation. A one-thread
budget falls back to the serial fixed-target loop. J is formed without a separate
generator minimization. Its image generators are used directly.
Use `--fast-i` to refresh J before each map. Its I constraints stay sequential;
K grouping and other compatible parallel paths still follow `--threads`. There
are no independent I/K parallel switches. Each worker
starts from the pass's shift image of K. By default, zero and graded-duplicate
image columns are discarded before appending: an identical column already
available at an earlier or equal degree covers a later copy; incomparable
degrees are kept. Each worker minimizes after an image brings its number of
newly retained columns to at least 256, and at the end of a nonempty batch.
Reduced worker sums are merged before the single preimage under the shift.
The adaptive restriction selection and convergence test are unchanged. Both
loops share the thread budget (initially 6 workers each with `--threads 12`):

```sh
python3 experiments/benchmark_torus_runtime.py --percentages 1 --threads 12
```

Add `--no-composition-generators` to skip the separate End_0 basis and all
composition-based generator selection. The direct A-1/2 quotient is still
computed, and both loops use its entire map basis; adaptive selection and K
column filtering remain active. For example:

```sh
python3 experiments/benchmark_torus_runtime.py --percentages 1 --threads 12  --no-composition-generators
```

Use `--composition-generators` to restore composition selection. The choice
is recorded in settings and `results.csv`. Disabled stages produce no timer
or map-reduction rows; their absence indicates they were skipped.

Use `--points 640` for the smaller sample-1 torus (1280 remains the default).
`--k-selection auto|always|never` controls only K's adaptive selection. Auto
is the default: after a nonempty K pass retaining m of N maps, it estimates
avoided image/sum work as `update_wall_seconds * (N-m)/m`. If that is less
than the measured selector cost, later K passes use the full map family.
The initial K=0 pass and passes selecting no maps do not train this rule.
This is a performance estimate; all constraints/images are still enforced.
I keeps adaptive selection. Restricted families cannot in general be reused:
I's target shrinks, while K's source grows, so an earlier dependence modulo
the target need not persist. `k_selection_disabled_after_pass` records the
automatic stop (0 means no stop). `k_updates` measures the elapsed image/sum
group, including worker merges; its nested worker timers must not be added
to it. After selection stops, restriction rows show the full family and zero
selection time.

The generator/runtime experiment options expose four independent stage switches:
`--[no-]nilpotent-certificates`, `--[no-]nilpotent-products`,
`--[no-]structured-action-generators`, and `--[no-]broad-action-generators`.
Certificates and structured action default on; nilpotent products and broad
action default off with zero rounds. The nilpotent group gates only certificates
and products. Neither ordinary action search depends on it. Stage aliases and
legacy numeric spellings remain accepted. Structured action is no longer
silently skipped when certificates fill their half-budget.

The current cumulative benchmark has separate rows for all four algorithms.
It uses eight nilpotent-product rounds and twelve broad-action attempts to
measure the optional searches; those positive counts are benchmark settings.
The targeted runner has 14 core cases and 29 cases with controls, including
global parallelism, standalone action searches and certificates/structured-action interactions.
Protocol `global-parallelism-v1` and a fresh default result directory
prevent grouped historical measurements from being reused. Preparing these
configurations does not execute them.

With positive `--composition-orbit-rounds`, `--scaled-orbit` enables an experimental search budget based on `q=dim Q`
and `e=dim End_0`, overriding the corresponding fixed count defaults:

- Attempts: `R = clamp(2*ceil(log2(q+1)), 12, 40)`.
- Maps per seed: `min(q, clamp(ceil(sqrt(q)), 8, 256))`.
- Supported pairs visited: `min(R*e, max(8192, 8*q))`, divided across attempts.
- Stop after eight consecutive low-gain attempts or a soft five-second limit
  per side, checked between products. Individual seed and product term caps
  remain in force.

Bounded seeds sample remaining maps and endomorphism actions reproducibly,
skipping summands that would exceed the density cap. This avoids rejecting
an entire broad sum just because the complement is too large. Each accepted
compression still carries the existing exact composition certificate.
`orbit.csv` records effective budgets, actual attempts/products, oversized
products, unaffordable seeds, accepted seeds, maps saved and time-cap stops.
The fixed search remains available by omitting `--scaled-orbit`;
`--composition-orbit-seed-basis` and `--composition-orbit-time-limit-ms`
also allow manual bounded searches without dimension scaling.

```sh
python3 experiments/benchmark_torus_runtime.py --points 640 --percentages 1 --threads 12  --scaled-orbit --composition-orbit-rounds 12
```

For a comparison retaining only direct factor certificates, disable the three
later composition searches:

```sh
python3 experiments/benchmark_torus_runtime.py --points 640 --percentages 1 --threads 12  --composition-nilpotent-rounds 0 --composition-nilpotent-seeds 0 --composition-orbit-rounds 0
```

Use `--points 1280` for the larger torus. This retains End_0 and the torus
benchmark's certificate/product budgets of 262144; it disables sampled lowering
products, small-seed trials and orbit search. The exact direct certificates
remain active. Compare full pruning time, since retaining more maps can lengthen
I and K. At 1% epsilon and 12 workers, this reduced the 640-point median from
36.879 to 33.604 seconds (three runs each). On 1280 points, two tuned runs took
370.842 and 360.866 seconds versus one completed 392.715-second reference;
additional reference attempts were interrupted and timed out. The
[parameter-tuning report](results/torus_parameter_tuning_2026-11-26/report.md)
archives the sweep, repeated comparisons, stage timings and exact output checks.

The following calibration measurements and command use the historical six-control
policy and an archived executable. Current runs use four controls:
`--structured-action-trials`, `--structured-action-seed-terms`,
`--composition-pair-visits`, and `--composition-product-terms`. The separate
completed-product and summand-count limits and their CLI flags have been removed.
Pair visits scale linearly with `max(1, dim(Q)/17240)`, trials and input entries
by its square root, and per-product terms remain fixed. Direct certificates
keep their independent candidate-visit cap. New settings and executable hashes
prevent resuming these historical measurements as current results.

The extended [640-point parameter search](results/torus_parameter_refinement_2026-11-26/report.md)
found a better region by increasing structured small-seed trials. These sums
combine maps with disjoint row and column supports. A useful setting allows up to
128 trials of up to 64 maps, with 262144 products and 524288 candidate-pair visits
per side; the larger search amortizes quotient-coordinate preparation:

```sh
python3 experiments/benchmark_torus_runtime.py --points 640 --percentages 1 --threads 12  \
  --composition-certificate-visits 262144 --composition-nilpotent-products 262144 \
  --composition-nilpotent-rounds 0 --composition-nilpotent-seeds 128 \
  --composition-nilpotent-seed-basis 64 --composition-nilpotent-seed-terms 256 \
  --composition-nilpotent-pair-visits 524288 --composition-orbit-rounds 0
```

Three-run confirmation medians were 29.552 seconds versus 33.580 for the earlier
direct-checks-only setting: 12.0% less total time. Adding four orbit trials gave
29.634 seconds, so it did not establish an advantage over the simpler recipe.
The report includes the full sweep, alternating confirmation runs, exact output
checks and stage-by-stage map-removal rates. Manual orbit comparisons omit
`--scaled-orbit`, which replaces fixed orbit budgets when orbit search is enabled.

The [1280-point transfer experiment](results/torus_1280_seed_transfer_2026-11-26/report.md)
found that copying this 640 recipe gave no runtime advantage: 367.683 seconds
versus a 360.165-second direct-certificate reference median. A joint rule based
on the quotient map-family size performed better. With `r = dim(Q) / 17240`,
scale product/pair budgets by `r` and seed trials, seed width and seed term cap
by `sqrt(r)`, rounding up. For 1280 this gives 1419197 products, 2838394 pair visits,
298 trials, 149 maps per seed and 596 terms per seed. Two runs took 333.962 and
335.830 seconds, a 334.896-second median and 7.02% less total time than the two
fresh controls. All six transfer outputs passed exact isomorphism checks.
Scaling only the work budgets gave no established improvement. This joint
recipe was measured on these two tori at 1% epsilon; other inputs need validation
before generalizing its performance claims. The current four-control policy
retains the scaling rule for pair visits, trials and input entries, without
the historical product-count or seed-width thresholds. These are not timing
measurements of the simplified policy. `--no-scaled-seeds` selects fixed count limits;
with scaling enabled the count flags specify calibration values. Lowering and
orbit rounds default to zero. Use a positive `--composition-orbit-rounds` value
when trying `--scaled-orbit`. The report includes full commands, stage times,
retained maps and per-pass selection costs.

The [640-point parallel study at 0.5% epsilon](results/torus_640_parallel_tuning_2026-11-27/report.md)
completed 28 full computations with a 12-worker budget and parallel I/K. Three
confirmation runs gave a 23.679-second default median. Disabling K selection
gave 23.258 seconds (1.78% lower), but the ranges overlap and one comparison was
slower; doubling seed product/pair budgets gave 24.004 seconds. Removing I
restriction selection, target-reducer reuse, the direct quotient, structured
seeds or K-column filtering was slower in the screens. The study keeps the
defaults and does not establish an epsilon-specific profile. The report includes
full settings, operation times, per-pass retained maps and exact output checks.

The same trace runner accepts Gaussian-cluster H0 inputs:

```sh
python3 experiments/benchmark_torus_runtime.py --family gauss_clust --points 1280 --percentages 1 --threads 12
```

The [1280-point H0 parameter study](results/gauss_h0_1280_parameter_tuning_2026-11-26/report.md)
tested ten generator-search configurations and seven full runs. At 1% epsilon,
two default runs had a 508.376-second median. The candidate
`--composition-nilpotent-product-terms 2 --composition-nilpotent-pair-visits 1048576`
had a 496.505-second median (2.34% lower), but the repeat improved by
only 0.36% and the observed ranges overlap. This does not establish a reliable
separate Gaussian H0 profile. Those options remain experimental overrides;
the automatic default is unchanged by the H0 study. All full outputs passed
exact isomorphism comparisons.

Its `SEEDS` trace rows record effective scaled limits and actual certificate
visits, certificates, pair visits, products, oversized products and retained
seeds. The map-reduction and operation CSVs retain their existing format.

Add `--no-filter-k-images` to restore the previous 16-map batches for comparison;
`--filter-k-images` enables the default explicitly. The setting is archived in
`settings.json` and `results.csv`. The results also count all K image columns,
zeros, graded duplicates and retained columns (`k_image_columns`,
`k_zero_columns`, `k_duplicate_columns`, `k_retained_columns`). These counters
exclude the initial shift image and worker merges. `k_sum` includes the cheap
filter and append work; `k_reduce` records full batch minimizations.
`i_thread_budget_max` and `k_thread_budget_max` record the largest worker limit
observed by each loop, including workers donated after its sibling finishes.
Those maxima may occur at different times. Adaptive restrictions recheck the
budget between 32-map batches; constraint/image groups recheck before launch.
Sequential operations retain their existing execution, and the total worker
budget is unchanged.

For separate archives of the three current variants:

```sh
python3 experiments/benchmark_torus_runtime.py --percentages 1 --threads 12 --output-dir experiments/results/torus_i_fast
python3 experiments/benchmark_torus_runtime.py --percentages 1 --threads 12 --standard-i --output-dir experiments/results/torus_i_fixed_serial
python3 experiments/benchmark_torus_runtime.py --percentages 1 --threads 12 --output-dir experiments/results/torus_i_fixed_parallel
```

The composition-search options from the other experiments are supported too.
The torus worker and ordinary pruning share the current defaults: 262144
independent certificate visits and the four structured-search controls.
For example, to supply their base values explicitly:

```sh
python3 experiments/benchmark_torus_runtime.py --percentages 1 \
  --nilpotent-certificate-visits 262144 \
  --structured-action-trials 128 --structured-action-seed-terms 256 \
  --composition-pair-visits 524288 --composition-product-terms 65536
```

The production path stores each map as one sparse coefficient column and lifts
only the active map. Restriction selection processes batches of 32 maps using
shared target reducers and one incremental independence reduction. Map order,
selected indices and the algebraic stopping criteria are preserved. Fast I
reuses its image and prepared target while I's embedded generators remain
identical; a different representation conservatively triggers a refresh.

Results are under
`experiments/results/torus_runtime_1280/`:

- `results.csv`: status, internal pruning time, process wall time, peak RSS,
  map counts, iterations and output sizes for each epsilon/repetition.
- `steps.csv`: every timed operation call, with start/end times, duration and
  I/K pass number. Unfinished operations have blank durations. Pass 0 denotes
  setup, finalization or an aggregate phase timer.
- `timings.csv`: completed calls and summed durations by operation, plus
  unfinished-call counts.
- `homomorphism_reductions.csv`: elapsed time and candidate/retained map
  counts for each composition-selection stage and each adaptive I/K pass.
  `end0` is an auxiliary dimension, not a remaining-map count. The direct
  quotient computes Hom and its quotient together; its input dimension is
  reconstructed as the quotient dimension plus the shift-image dimension.
  Composition stages are shared setup, per-side setup, certificates,
  lowering products, small seeds, complement/orbit reduction and output.
  `coordinate_setup_included` is already inside the stage that first needs it.
- A timestamped archive contains these CSVs, settings, input/binary hashes,
  build configuration, the completed output as `.output.scc`, full stderr and raw `.trace.tsv` start/end events,
  flushed during execution. Completed steps survive a timeout or interruption.

Setup dimensions, map counts and the peak RSS reached by setup are emitted
before I/K begin, so these remain available if a later phase fails. On a failed
run, recorded peak RSS is a lower bound on the process's eventual peak.

The setup breakdown separates End_0, the direct Hom quotient and composition
generator selection (including its coordinate setup). `map_lifts` records
coefficient-family setup; `i_map_lifts` and `k_map_lifts` record temporary
map construction during I/K updates. I/K
operations include restriction selection, target preparation, images,
preimages, reductions and convergence checks.
`i_shift` measures forming J from the image generators. `i_intersection` measures merging the
parallel workers' submodules. Parallel I operation totals sum durations across
workers and can exceed the I phase's wall time. `i_preimage` solves the
combined preimage/intersection constraint; `i_reduce` minimizes its result.
`i_merge_reduce` is the minimization already inside `i_intersection`.
`k_merge` measures summing
reduced K worker results, including `k_merge_reduce`; parallel K operation
totals also sum worker durations. Generator events inside parallel groups
describe worker-local I or L rather than one sequential state. Loading/sorting is timed
separately; pruning excludes input loading and SCC output, as in the runtime
benchmark. Timings include trace overhead. `total` contains the other pruning
stages, `basis` contains the End/quotient/composition breakdown, and I/K phases overlap when
multiple workers are used; do not add nested or overlapping rows.
Likewise, `k_shift` is inside `k_image`, `k_shift_reduce` is inside `k_shift`,
`k_preimage_reduce` is inside `k_preimage`, and `k_sum_reduce` is inside
`k_sum`. Subtract the nested duration to obtain the parent's time excluding
minimization. All other new minimization rows are also subtotals, not extra
work to add to their parent timers.

Run the small regression check with
`python3 -m experiments.support.check_torus_runtime`.

I minimization is amortized by default in production and
`benchmark_torus_runtime.py`. Each constraint uses cheap parent-relation
cleanup (`i_cleanup`); exact minimization (`i_reduce`) runs only when
the worker's generator count reaches twice its count after the last exact
minimization, and at the end of a worker group or serial pass. Worker results
are fully minimized before merging, and pass-end convergence checks still
use exact containment. Use `--no-amortize-i-reductions` for the per-map
comparison control, or `--amortize-i-reductions` to enable the default explicitly.
K keeps its existing rule. Historical mask and cumulative switch comparisons
explicitly retain per-map I minimization.

The 2026-11-27 comparison used the sample-1 Gaussian torus H1 inputs at 0.5%
epsilon, 12 workers, current parallel Hom setup, and one frozen executable.
All-core runs began after the existing torus/random job exited. Fresh-process
orders were baseline/adaptive/adaptive/baseline/baseline/adaptive at 640 points
and baseline/adaptive/adaptive/baseline at 1280 points. Median pruning times:

| Points | Runs per strategy | Per-map minimization | Delayed minimization | Time saved |
| --- | --- | --- | --- | --- |
| 640 | 3 | 11.307 s | 10.382 s | 8.19% |
| 1280 | 2 | 158.291 s | 141.839 s | 10.39% |

Including worker merges, exact I minimizations fell from 2,783 to 74 at 640
points, and from 23,089 to 172 at 1280 points. I-phase median wall times fell
by 11.83% and 12.93%. The observed total-time ranges were 11.296–11.508 s
versus 10.075–10.615 s, and 151.566–165.015 s versus 139.313–144.366 s.
Peak RSS stayed below 911 MiB at 640 points and 3,841 MiB at 1280 points.
All outputs passed exact module-isomorphism checks; serial/parallel pruning
pair checks and an explicit within-pass growth-guard regression also passed.
Raw runs, source snapshots, build settings and the frozen worker are archived
under `results/i_reduction_comparison_2026-11-27/`; see `comparison.csv` and
`summary.json`. This measured improvement is now the production default; the
growth factor has not been exhaustively tuned for other presentations.

To measure how many generators **I and K hold throughout pruning**, relative to
the presentation of X:

```sh
cmake --build build --target pruning_torus_runtime -j 2
python3 experiments/benchmark_generator_sizes.py
```

This reuses the production worker and the shared sample-1 Gaussian torus H1,
Gaussian clusters H0 and complete immune H1 inputs at **640 and 1280 target
points**. Actual observed point counts are retained (the 1280 immune input has
1281 cells). Defaults are **0.5%, 1% and 2%** epsilon, the standard I rule,
automatic workers, a 600-second deadline and a 12288 MiB memory limit per run.
Use `--fast-i` to measure the fast I rule instead. Other examples:

```sh
python3 experiments/benchmark_generator_sizes.py --sizes 640 1280 2560 --percentages 1 2
python3 experiments/benchmark_generator_sizes.py --families torus_gauss --sizes 1280 --timeout 1800
python3 experiments/benchmark_generator_sizes.py --input test_presentations/test8.scc --percentages 10 --threads 1
```

Results are saved under `experiments/results/generator_sizes/`:

- `results.csv`: input generators and relations, peak stored and peak reduced
  I/K generator counts, final counts, iterations, runtime, status and ratios.
  `i_peak_generators`/`k_peak_generators` include unreduced candidates;
  `i_peak_reduced_generators`/`k_peak_reduced_generators` exclude them.
- `generators.csv`: initial counts, each I update and K preimage before/after
  minimization, pass endings and final counts. Separate J and L rows track
  `J=eta(I)` and `L=eta(K)+sum f(K)`, including L's unreduced accumulation batches.
  `map` is the 1-based index in the phase's full map family, before adaptive
  restriction; 0 means no individual map. Pass 0 denotes initialization or the Q=0 shortcut.
- Each count is divided by both `generators(X)` and
  `presentation_size=generators(X)+relations(X)`. Zero denominators give blank
  ratios. Counts are columns of the actual generating families, with no extra
  minimizations or submodule presentations. The initial I uses the supplied
  generators of X; internal kernel workspaces are not measured.
- A timestamped archive retains settings, hashes, raw flushed traces, stderr
  and CSVs. Timeouts/interruption preserve completed events; their peaks are
  labelled lower bounds and missing counts stay blank. The algorithm, including
  final quotient formation, runs in a fresh process for every input/epsilon.

Run the small regression check with
`python3 -m experiments.support.check_generator_sizes`.

For the **0.5% generator-growth curves through 640 points**, rerun all six
target sizes with a **one-hour deadline per input**:

```sh
python3 experiments/benchmark_generator_sizes.py --sizes 20 40 80 160 320 640 --percentages 0.5 --timeout 3600 --output-dir experiments/results/generator_sizes_to640_eps0p5_1h
python3 experiments/benchmark_generator_sizes.py --sizes 1280 --families gauss_clust --percentages 0.5 --timeout 3600 --output-dir experiments/results/generator_sizes_gauss_clust_1280_eps0p5_1h
python3 experiments/benchmark_generator_sizes.py --sizes 1280 --families torus_gauss immuno --percentages 0.5 --timeout 3600 --output-dir experiments/results/generator_sizes_h1_1280_eps0p5_1h
python experiments/plot_generator_sizes.py
```

Use a Python with Matplotlib for the plotting command. It saves a PNG, an SVG
and `percentages.csv` in `results/generator_sizes_eps0p5_1h`. It combines the
six-size sweep with the additional target-1280 results for all three families
(the selected immune sample contains 1281 cells).
The three panels each show two curves:
the peak reduced generator counts of I and K, divided by
`generators(X)+relations(X)` and multiplied by 100. Both axes are logarithmic,
and horizontal positions use module size `n=generators(X)+relations(X)`.
Tick labels show `n`, with actual point counts in brackets underneath
(including the 41-cell immune sample near target 40). The panels share
their percentage scale; the dotted line
marks 100%. Unfinished phases appear as lower-bound arrows, and zero values
are explicitly noted rather than replaced by artificial positive values.
Supply `--input PATH/results.csv [OTHER/results.csv ...]` to plot archived runs,
and `--output-dir PATH` to choose a different output directory. Check the plot with
`python -m experiments.support.check_generator_size_plot`.

To run the End-size benchmark on the two **1280-point** examples (Gaussian
torus H1 and Gaussian clusters H0), at **0.1% and 1.0%** epsilon:

```sh
cmake --build build/local-release --target hom_reduction_benchmark -j 2
python3 experiments/benchmark_end_sizes.py
```

This produces four cases, using synthetic sample 1 (RNG seed 42), under
`experiments/results/End_sizes/`. Each case has a 600-second process deadline
and 12288 MiB memory limit. Older seven-input tables and focused 640-point or
immune runs remain historical; their selection shortcuts have been removed.
Rebuild the worker first: the runner requires `end_size_pipeline=2`, which
includes full-family passes in restriction summaries when selection is skipped.

For these same two examples, compute dimensions and left/right E-generators of Q
without running the later pruning iterations:

```sh
python3 experiments/benchmark_end_sizes.py --generators-only
```

This writes `dimensions.tex`, `generators.tex` and their combined `results.tex`
under `experiments/results/End_sizes/`, with CSV data, settings and archived
logs. E is End_0; both generating families generate Q under its respective
E-action. Their cardinalities are certified upper bounds, not minimum generator
numbers. To select just one input, add `--families torus_gauss` or
`--families gauss_clust`. The existing
`--input PATH.scc` option selects one arbitrary presentation.

To time every restriction reduction on the 1280-point Gaussian torus, including
the later pruning passes:

```sh
python3 experiments/benchmark_end_sizes.py --families torus_gauss --time-steps --output-dir experiments/results/End_sizes_torus_1280_timed
```

`--time-steps` defaults to off. When enabled, `restrictions.csv` has an additional
`seconds` column for each I/K pass's restriction selection, including zero-retained
passes. These times measure restriction and independence reduction, excluding
the subsequent submodule updates. `timings.csv` already records the main stages
(End spaces, quotient, coordinate setup, combined left/right generator selection),
total restriction-selection times, and full I/K phase times. Restriction-selection
times are included in the phase times; do not add them again. The worker accepts
the same `--time-steps` flag. Existing stage timers remain enabled in the benchmark.
Summary totals and maxima include every pass's retained family. If automatic K
selection stops, later passes retain the full family and have zero selection time.
Captions refer to recorded composition settings rather than claiming that every
optional search ran. Certificates and structured action default on; nilpotent
products and broad action (Complement-orbit) default to zero rounds, hence off.

The End-size benchmark uses the explicit quotient route. Its `Quotient seconds`
column measures normalization of the shifted End_0 image and quotient reduction;
it excludes the separately timed End_0 and End_(2 epsilon) computations. For a
comparison with the direct single-solve Q routine on the same 1280-point torus,
run the existing paired benchmark:

```sh
cmake --build build/local-release --target end_quotient_benchmark -j 2
python3 experiments/benchmark_end_quotient.py --sizes 1280 --families torus_gauss --percentages 0.1 1 --repeats 1 --output-dir experiments/results/end_quotient_torus_1280_comparison
```

This records both methods in `results.csv`, using a fresh process for each.
`explicit_seconds` includes End_0, shifted End and quotient formation;
`explicit_with_E_seconds` excludes End_0, which is useful when E is already
available for module actions. `end_d_0_seconds` measures the direct Q computation
without an End_0 basis. Dimensions must agree before speedups are reported.

For curves on the three **320-point** examples, sweep epsilon from **0% to 5%**
inclusive in **0.1%** steps (51 measurements per input):

```sh
python experiments/end_quotient_curve.py
```

Use a Python environment with Matplotlib installed (`python` in the local
Anaconda environment already has it). This saves all 153 measurements to
`experiments/results/end_quotient_curve/results.csv` and opens one figure with
Gaussian torus, clusters and immuno panels. Each panel shows
`dim End_(2 epsilon)` and `dim Q`, with `Q=End_(2 epsilon)/(eta End_0)`.
Save the figure manually using the Matplotlib toolbar; no plot file is written.
The inputs and per-axis percentage convention match the End quotient size
experiment. `End_0_dimension` and actual epsilon coordinates are also in the CSV;
settings, raw observations and worker logs are archived per run. The CSV is
updated after every measurement; failed or pending dimensions stay blank and
appear as gaps in the plot. To compute without a window or reopen the CSV later:

```sh
python experiments/end_quotient_curve.py --no-plot
python experiments/end_quotient_curve.py --plot-only
```

For the same sweep on the three **640-point** examples:

```sh
python experiments/end_quotient_curve.py --points 640
python experiments/end_quotient_curve.py --points 640 --plot-only
```

The 640-point CSV and archived logs are saved separately under
`experiments/results/end_quotient_curve_640/`. The figure uses the same titles
and legend, with no y-axis label.

Compare the explicit quotient computation with the new single-solve `End_d_0`
routine on the precomputed Gaussian torus H1, clusters H0 and immune H1 inputs:

```sh
cmake -S . -B build/local-release -DCMAKE_BUILD_TYPE=Release
cmake --build build/local-release --target end_quotient_benchmark -j 2
python3 experiments/benchmark_end_quotient.py
```

The default sweep doubles target sizes from 20 through 2560 and uses 0.5%, 1%
and 2% epsilon. For a shorter comparison, add `--sizes 80 160 320`,
`--families torus_gauss immuno`, or `--percentages 1`. Inputs are synthetic
sample 1 (RNG seed 42) and complete observed clouds; actual point counts are
recorded separately. No inputs are regenerated.

Each method runs in a fresh process with A-1/2. The explicit route computes
End_0 and then calls the supplied-E overload; the new route calls
`End_d_0_coefficients(eta, algorithm)` without an E basis. Internal times exclude
loading, sorting, initial row caches and shift setup. `speedup_explicit_over_new`
is explicit total time divided by new time; values above one favor the new
routine. `speedup_with_E_over_new` compares the explicit time after End_0 is
available against new time. The latter is useful when E is already needed for
composition. Both ratios are left blank on a failure or dimension mismatch.

Results are saved after each completed pair to
`experiments/results/end_quotient_comparison/results.csv`; timestamps archive
settings, hashes, raw repetitions and process logs. The script checks shifted
Hom, quotient and shift-image dimensions. It reports medians of three paired
runs, alternating method order; a first pair with either timing over five seconds
is used alone. Defaults are 600 seconds and 12288 MiB per process, configurable
with `--timeout` and `--memory-limit-mb`. Interrupting preserves completed pairs.
Run the small regression check with
`python3 -m experiments.support.check_end_quotient_benchmark`.

Generation reuses matching presentations. Pass `--immune-repo PATH` to the
generator if the immune checkout is elsewhere. Benchmark sizes, epsilon values,
repeats and limits are defined at the top of the benchmark scripts; `--help`
lists available command-line overrides.

Results are under `experiments/results/`:

- `runtime/`: `table.csv` and `table.tex`.
- `optimizations/`: cumulative `table.*`, overall `speedups.*`, incremental
  `step_speedups.*`, raw observations and effective settings.
- `End_sizes/`: `results.csv` and `results.tex`, plus separate `timings.csv` and
  per-pass `restrictions.csv`, with an archive for each run.
- `end_quotient_size/`: `results_320.csv`, `results_640.csv`, `results_1280.csv`
  and matching `.tex` files; `results.tex` contains all three tables. Each has
  three dimension rows and nine data columns (torus, clusters, immuno, each
  at 0.5%, 1% and 2%). Settings, raw observations and logs are archived per run.
- `end_quotient_curve/`: `results.csv`, with 51 epsilon values per 320-point
  input, plus an archive for each run. Plots open interactively and are not saved.
- `end_quotient_curve_640/`: the same sweep and CSV layout for 640-point inputs.

Raw observations and settings are saved alongside the tables. Runtime and
optimization runs resume matching interrupted runs; changed inputs, binaries or
settings preserve earlier results in separate directories. The size experiment
starts a new archived run on every invocation.

## What is measured

All experiments use Hom Algorithm A-1/2. Epsilon scales each bounding-box side over generator and relation degrees
separately: `epsilon = (P/100 * Lx, P/100 * Ly)`. Raw epsilon and shift values
are vectors. Results from the previous largest-side convention remain in their
existing files; rerun an experiment to measure the new convention.

- **Runtime:** pruning with all optimizations, over synthetic point counts
  20, 40, 80, 160, 320, 640, 1280 and 2560, plus complete LargeHypoxicRegion2;
  epsilon values are 1%, 2%, 4% and 8%. Paper Region 1 remains excluded from the default runtime sweep.
- **Optimizations:** thirteen cumulative configurations: **Full End → Quot →
  Direct Q → Proj → Reuse → Amort → K filter → Nilpotent certificates →
  Structured action → Nilpotent products → Broad action → Adaptive → Fast I**.
  Nilpotent products use eight rounds and broad action uses twelve attempts,
  explicitly differing from their zero-round production defaults. Every row
  retains preceding improvements, with K filtering superseding the older
  batching schedule. The targeted suite adds parallel grouping and independent
  off/interaction comparisons. Historical grouped measurements are preserved.

- **End sizes:** exactly two point sets, independent of the optimization
  selection: the **1280-point Gaussian-noise torus H1** and **1280-point
  Gaussian clusters H0**, synthetic sample 1 (RNG seed 42). Epsilon values
  are **0.1% and 1.0%**, giving four rows without seed averaging. The table shows `dim End_0`,
  `dim End_(2 epsilon)`, `dim Q` for `Q=End_(2 epsilon)/(eta End_0)`, the
  selected left/right generator counts `|B_l|` and `|B_r|` with the recorded composition settings,
  and the maximum retained I/K restriction counts over actual pruning passes.
  `restrictions.csv` lists every pass, including initial and terminal zeros
  and full-family passes after automatic K selection stops;
  timings are separate. The worker reuses its computed quotient and selected
  families during those loops. End_0 supplies the action on Q; its basis is
  not replaced by B_l or B_r. The implementation note is
  `explanations/budgeted_composition_generators.tex` (and its compiled PDF).
  Nilpotent reduction now first certifies single-row/column quotient maps by
  elementary lowering factorizations, inserting their known unit coordinates
  without multiplication or a coordinate solve. Known valid factors are tried
  first; up to 128 additional candidates per side receive cached relation checks.
  Quotient coordinates are prepared only when a product or a newly constructed
  factor's membership check needs them. Both factors must be module maps;
  a new intermediate factor must also belong to the supplied Hom subspace.
  Structured action and broad action have their own switches and do not depend
  on the nilpotent gate. Filling the certificate allowance no longer skips
  structured action. Successful certificates
  share the nilpotent-reduction product budget. Set
  `--composition-certificate-visits 0` to disable this pass for comparisons
  (default cap: 262144 candidates per side).
  With current defaults, certificates have at most half the effective scaled
  product allowance; certificates plus ordinary seed products share its full
  allowance. Sampled lowering and Complement-orbit rounds default to zero;
  they remain available through their explicit count flags.
  All three current explanatory notes include the same
  [production algorithm](../explanations/benchmark_optimizations.tex),
  covering candidate order, relation checks, rollback and stopping.
  In the earlier fixed-budget experiment on the 1280-point torus at 1% of each
  bounding-box side, that version took a median 0.110985 seconds over three runs, versus 35.986382
  seconds for the preceding certificate version, including coordinate setup.
  It kept 89238 maps on each side, versus 89176/89181 previously. Computing
  E/Q and later pruning are outside those times. Raw measurements are in
  `results/nilpotent-1280-2026-11-25/`.
  The production benchmark's `quotient_coordinates` row is now zero; any
  required coordinate preparation is included in `composition_generators`.
  The standalone worker's `--compare-methods` mode retains the older separate
  method and full-space comparisons.
- **End quotient size:** Gaussian-noise tori (H1), Gaussian clusters (H0) and
  immune samples (H1) at target sizes **320, 640 and 1280**, using synthetic
  sample 1 and the complete observed clouds. Epsilon values are 0.5%, 1% and 2%.
  The worker's `--dimensions-only` mode stops after `dim End_0`,
  `dim End_(2 epsilon)` and `dim Q`, skipping generator selection and pruning.
  Each invocation starts a new archived run and updates the three size tables
  after every measurement; completed dimensions survive a later timeout.

Inputs share `experiments/data/manifest.csv`: noisy tori (H1), Gaussian clusters
(H0), a noisy 2-sphere (H2) and observed immune clouds (H1). Synthetic RNG seeds
are 42, 43 and 44; observed clouds are used whole. Presentations use the sublevel
Delaunay–Čech bifiltration with radius and negative normalized Gaussian KDE
(log KDE in original spatial units for the two complete large hypoxic clouds).
Sampling and bandwidth details are in [generate_data.py](generate_data.py).

Runtime and optimization tables report internal pruning time, including Hom
construction and final minimization, excluding input loading and SCC output.
Process wall time is recorded separately. Up to three repetitions are summarized
by their median; a first run over five seconds is used alone. Optimization tables
average these medians equally across seeds; runtime keeps seeds separate.
Speedups are `100 * (Base / Variant - 1)`; Quot uses
`100 * (Full End / Base - 1)`. Each process has a 600-second deadline, except
LargeHypoxicRegion H1 in the End-size experiment: its deadline is **60 minutes
per epsilon**, configurable with `--large-timeout` (seconds). The sampled memory
limit is 12288 MiB. Failures are recorded as statuses, not timings.
