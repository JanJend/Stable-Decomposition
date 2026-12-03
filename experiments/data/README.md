# Experiment data

Run these commands from the repository root:

| Script | Purpose |
| --- | --- |
| `generate_data.py` | Synthetic point clouds, immune-cell inputs, and Function-Delaunay presentations |
| `generate_harvard_crops.py` | Nested Harvard CRC1_097 CD45+ crops and minimal H1 presentations |
| `generate_hypoxic_subsamples.py` | Nested hypoxic Region 1 samples and Hilbert-function comparisons |
| `generate_graphs.py` | Connected-graph inputs for I/K growth; called by the benchmark |
| `plot_pointsets.py` | Input-cloud and Hilbert-function galleries |

For a small point-cloud example that does not require Function-Delaunay:

```sh
python experiments/data/generate_data.py --families torus_gauss --sizes 20 --seeds 42 \
  --pointsets-only --output-dir experiments/data/example
python experiments/data/plot_pointsets.py --pointsets-only --data-dir experiments/data/example
```

Each script accepts `--help`. The default generation sweep includes sizes up to
163840 points; select `--families`, `--sizes` and `--seeds` for a smaller run.
Generation requires NumPy; large-cloud KDE also uses scikit-learn.
Omit `--pointsets-only` to compute presentations, which requires a built
`../function_delaunay/build/main`.
Plotting requires Matplotlib, and Hilbert plots use `build/experiment_hilbert`.
Harvard crops additionally require the source archive described in the
[experiment instructions](../README.md#harvard-colorectal-cancer-immune-cell-crops).

The shared bundle contains `manifest.csv`, `point-sets/`, and `presentations/`.
The manifest records input paths, generation settings, status, and hashes.
`--output-dir` selects a separate generated bundle. Existing versioned inputs
remain available; newly generated data, logs, and plots are ignored by Git.

See the [experiment instructions](../README.md#build-and-prepare-inputs) for
build commands, sampling protocols, and use of these inputs in the runtime,
optimisation, End/quotient-size, and I/K-growth experiments. Random-presentation
inputs for I/K growth are generated through
`benchmark_generator_sizes.py` into each run's input archive. Connected-graph
generation lives in `generate_graphs.py`, an internal helper called by that
benchmark; it preserves the seeded graphs used by the paper.

## Nested hypoxic runtime inputs

`generate_hypoxic_subsamples.py --dataset LargeHypoxicRegion2` selects the larger
21,124-point region. The default dataset remains the 15,724-point
`LargeHypoxicRegion` (Region 1). Prepare a full reference with log KDE, bandwidth
120 and original coordinates before generating subsamples. Every subsample uses
the first n entries of one seeded permutation of the unique source coordinates;
its stored indices are sorted only for deterministic file order. KDE is refitted
and min–max normalized per cloud. Evaluation is exact through 4096 points and
uses the same ball-tree Gaussian KDE above that, with relative tolerance 1e-6.

The [controlled runtime instructions](../README.md#controlled-region-2-series-nested-inputs-and-three-repetitions)
give the complete generation and benchmark commands for the eleven paper sizes.
They use separate `hypoxic_region2_full_logkde120/` and
`hypoxic_region2_nested_paper_sizes_seed42/` bundles and do not replace older
inputs. `--skip-hilbert-plots` prepares all point sets and minimal H1 modules
without the optional Hilbert-grid rendering. Omitting it retains the comparison
plots and requires the renderer. The full reference is included automatically.

## Large synthetic sampling

`generate_data.py` defaults to sizes 20, 40, 80, 160, 320, 640, 1280,
2560, 5120, 10240, 20480, 40960, 81920 and **163840**, doubling at every step. Existing benchmark
size selections and archived inputs keep their original definitions.
The `gauss_clust5` family preserves the original three-cluster
`gauss_clust` family and all existing family RNG seeds.

Generate the two families into their own experiment bundle, then plot the
largest cloud from each (all 163,840 points are included):

```sh
python experiments/data/generate_data.py --families torus_gauss gauss_clust5 --seeds 42 \
  --pointsets-only --output-dir experiments/data/large_synthetic_3d_seed42
python experiments/data/plot_pointsets.py --pointsets-only --largest-only \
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
requires scikit-learn as well as NumPy; plotting needs Matplotlib. Install the versions in `experiments/requirements.txt`.
`--kde-method exact` retains pairwise evaluation when explicitly requested.
The manifest records the method, tolerance, bandwidth, query count, seed,
normalization and file hash. `--pointsets-only` records `pointset_only` status
and skips Function-Delaunay. Omit that flag later to generate the default
H1 torus and H0 cluster presentations from the same deterministic clouds.
The plots and HTML gallery are under the bundle's `pictures/` directory.

## External sources

Keep large raw downloads out of Git. Download them from their authors, retain
attribution and upstream terms, and regenerate presentations locally. All paths
in a manifest are relative to the directory containing that manifest; `synthetic`
is a source label. Internal execution may resolve paths to locate files, but no
machine-specific absolute data paths are stored in the shared manifest.

### Harvard CRC atlas

The atlas is publicly available from [Lin et al., Cell (2023)](https://doi.org/10.1016/j.cell.2022.12.028).
Use the five files `dataCRC1_097.zip.001` through `.005` from the
[pinned authors' release](https://github.com/labsyspharm/CRC_atlas_2022/tree/146d02f4f267c1674b1a787cb2748f7d9f2d7d77/data_example_CRC1_097).
The [Zenodo record](https://zenodo.org/records/7554924) identifies its terms as
“Other (Attribution)”; this repository does not relicense or redistribute the
raw archive. Follow the source's terms and cite the authors when using it.

Copy all five parts into `experiments/data/sources/harvard_crc_atlas_2022/`,
then run from the repository root:

```sh
cat experiments/data/sources/harvard_crc_atlas_2022/dataCRC1_097.zip.00[1-5] > experiments/data/sources/harvard_crc_atlas_2022/dataCRC1_097.zip
python experiments/data/generate_harvard_crops.py --sizes 20 40 80
```

The assembled archive must have SHA-256
`3d012d37da042a5f8b599950ddab2612f7d34793708c96f274917592d43281d6`;
the generator verifies it. Omit `--sizes` to generate the full 14-crop series.
Default family selections include only prepared external inputs; explicit dataset
selections still fail if their input is missing. Rows marked `external` distinguish
these optional downloads from missing bundled fixtures, which remain errors.
The manifest lists the full series for provenance, but Harvard presentations
are not shipped: generate the requested sizes before running the colorectal
benchmark. See the [crop protocol](../README.md#harvard-colorectal-cancer-immune-cell-crops).

### Original immune-cell regions

Download [SpatialPatterningOfImmuneCells](https://github.com/MultiparameterTDAHistology/SpatialPatterningOfImmuneCells)
into `../SpatialPatterningOfImmuneCells/` (or use `--immune-repo` with a relative
path). Extract `1.5mmRegions.zip` there to create `1.5mmRegions/`, and retain
`LargeHypoxicRegion.csv` and `LargeHypoxicRegion2.csv` at its root. Follow its
source attribution and data terms. The bundled small presentations do not need
this download; it is needed to regenerate them or create hypoxic subsamples.

### Function-Delaunay (optional generation tool)

[Function-Delaunay](https://bitbucket.org/mkerber/function_delaunay/) converts
point clouds to presentations. Clone it into `../function_delaunay/`, install
CGAL, Eigen and GUDHI headers as described by its README, and build its `main`
executable in `../function_delaunay/build/`. All generation commands accept
`--function-delaunay` to select another executable. These geometry dependencies
are not required by lopper itself. Point-cloud-only generation also works without
them using `--pointsets-only`.
