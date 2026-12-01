# Experiments

The main measurement commands are:

| Script | Purpose | Selection |
| --- | --- | --- |
| `benchmark_runtime.py` | Production pruning runtime | `--families`, `--datasets`, `--sizes`, `--percentages` |
| `benchmark_generator_sizes.py` | I/K generator growth for every supported model | `--models`, `--sizes`, `--parameters`, `--percentages` |
| `benchmark_end_quotient.py` | End/quotient dimensions, reduction pipeline, or method comparison | `--measure`, `--families`, `--sizes`, `--percentages` / `--epsilon-range`, `--output` |
| `benchmark_optimizations.py` | Named optimization contributions across torus inputs | `--threads`, `--manifest`, `--lopper` |
| `benchmark_optimization_case.py` | Named optimization contributions on one input | `--dataset`, `--percentage`, `--threads` |

Run commands from the repository root. `--help` lists all controls.
Existing result archives are preserved; their source snapshots and settings describe
historical measurements, not measurements of current defaults. The old protocols
and mathematical/sampling details are retained in [HISTORY.md](HISTORY.md).

## Build and prepare inputs

```sh
cmake --build build --target lopper pruning_random_runtime pruning_torus_runtime hom_reduction_benchmark end_quotient_benchmark experiment_hilbert -j 2
cmake --build ../Persistence-Algebra/build --target random_module -j 2
python experiments/generate_data.py
```

The shared bundle is `experiments/data/manifest.csv`. Geometric family names are
`torus_gauss`, `torus_uni`, `gauss_clust`, `gauss_clust5`, `S2`, and `immuno`, using H1, H1, H0, H0,
H2, and H1 respectively. Synthetic inputs normally have three seeded samples. Prepare presentations for all selected families/sizes before measuring them.
End/quotient and I/K measurements use synthetic sample 1; runtime uses all prepared
samples. Epsilon percentages scale each presentation bounding-box side separately;
pruning uses the resulting shift `2*epsilon`.

`generate_hypoxic_subsamples.py` prepares nested Region 1 samples at 5120 and
10240 points and compares their H1 Hilbert functions with the full cloud. Pass
its separate manifest to a measurement command to use that bundle.
`plot_pointsets.py` creates the shared input/Hilbert gallery.

## Large synthetic 3D point sets

Generate density-annotated point sets at 14 sizes, from 20 through **102400**
points, in a separate experiment bundle:

```sh
python experiments/generate_data.py --families torus_gauss gauss_clust5 --seeds 42 \
  --pointsets-only --output-dir experiments/data/large_synthetic_3d_seed42
python experiments/plot_pointsets.py --pointsets-only --largest-only \
  --data-dir experiments/data/large_synthetic_3d_seed42
```

`torus_gauss` uses Gaussian noise (sigma 0.27) and 3% clipped Cauchy outliers;
`gauss_clust5` uses five Gaussian clusters in R3 and 5% clipped Cauchy outliers.
The requested count includes outliers. The original three-cluster family is
preserved. Files contain `x y z codensity`, and the manifest records seeds,
normalization, bandwidths, density methods and hashes. The 28 seed-42 clouds
are prepared; presentations are generated separately by omitting `--pointsets-only`.

NumPy is required, with scikit-learn for automatic ball-tree KDE above 4096
points (relative density tolerance 1e-6); Matplotlib creates the plots.
Torus bandwidth selection above 4096 points uses 1024 deterministic LOO queries
against all other points. Large plots pair a translucent 3D view with an XY
projection, both coloured by normalized KDE. The projection draws denser
points last; both views include every point. Open the bundle's
`pictures/index.html` for the largest examples. Full sampling details are in
[the sampling notes](HISTORY.md#large-synthetic-3d-point-sets-through-102400-points).

## Runtime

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
copied and hashed into a timestamped run beneath `results/generator_sizes/`.
`results.csv`, `generators.csv`, `steps.csv`, raw logs and observations retain stage
counts/timings and unfinished-phase lower bounds. Peak reduced I/K counts exclude
raw and partially cleaned events and are normalized by supplied `g+r`.

For an explicit 2D Fast I comparison, select `--worker build/pruning_torus_runtime
--parameters 2 --fast-i`; the default dimension-aware worker uses fixed-target I.
`plot_random_generator_sizes.py --input PATH/results.csv` plots the combined model
schema. `plot_generator_sizes.py` retains support for older geometric CSVs.
`investigate_cluster_structure.py` remains a structural audit/control tool.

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
python experiments/benchmark_end_quotient.py --plot-only --x-axis epsilon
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

Results default to `results/end_quotient/`, with distinct timestamped logs and
settings for each run. Limits are 600 seconds per process and 12288 MiB. The default
worker is `build/local-release/hom_reduction_benchmark` for dimensions/pipeline or
`build/local-release/end_quotient_benchmark` for methods; `--worker` overrides it.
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
python3 experiments/benchmark_optimizations.py --dry-run
caffeinate -i python3 -u experiments/benchmark_optimizations.py
```

Defaults select the original Gaussian torus H1 inputs: sizes 160, 320, 640;
seeds 1, 2, 3; epsilon 0.1% and 1% of each bounding-box side. This gives **180
configurations** before repeats. Cases taking at most 5 seconds on their first
measurement receive up to three repetitions; longer cases receive one. Each
measurement has an **8-hour process deadline** (`--timeout 28800`), not an
8-hour limit for the full experiment. `--threads` affects only the final step.

Unlisted settings stay fixed: IPreInt, KBatch, KFilter, IReduceBatch and BudgetScale
on; K selection auto; the optimised Hom algorithm; sampled nilpotent products and
broad orbit search off with zero rounds. The protocol is `lopper-paper-table-v2`;
historical data are not mixed into this rerun.

Results go to `experiments/results/optimizations_serial_paper/`. The directory
contains a frozen worker executable, input/executable hashes, explicit settings,
raw observations and a complete profile log for each measurement. Repeating the
same command resumes matching results. The paper fragment is
`optimization_step_impact_table.tex`, with raw factors in `step_factors.csv`.
Factors use equal-weight means of seed medians; missing or failed seeds never
silently disappear from an average. Existing percentage reports are also retained.

Use the [current explanation](../output/pdf/lopper_optimizations.pdf) for names,
defaults and mathematical details. Historical backfill/replay helpers retain their
archived protocols. `benchmark_torus_runtime.py` remains a detailed stage profiler;
`support/aida_runtime.py` measures AIDA decomposition before/after pruning.

Small regression checks (no full benchmark sweep):

```sh
MPLBACKEND=Agg python -B -m experiments.support.check_consolidated_experiments
python -B -m experiments.support.check_generator_sizes
MPLBACKEND=Agg python -B -m experiments.support.check_random_generator_sizes
python -B -m experiments.support.check_end_quotient_benchmark
```
