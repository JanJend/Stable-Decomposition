#!/usr/bin/env python3
"""Build nested hypoxic-region subsamples and their H1 modules."""
import argparse
import os
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

# Allow direct invocation from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from experiments.data.generate_data import HYPOXIC_BANDWIDTH, KDE_EXACT_LIMIT, KDE_TREE_RTOL, with_codensity, write_manifest
from experiments.support import DATA, ROOT, input_lock
from experiments.support.runtime import digest
from experiments.support.scaling import presentation_info


def nested_indices(count, sizes, seed):
    if not sizes or min(sizes) < 3 or max(sizes) > count or len(set(sizes)) != len(sizes):
        raise ValueError("Expected distinct sample sizes between 3 and the full cloud size")
    order = np.random.default_rng(seed).permutation(count)
    return {n: np.sort(order[:n]) for n in sorted(sizes)}


def compare_grids(records, directory, extent, vmax, *, dataset="LargeHypoxicRegion", seed=42):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import ScalarFormatter

    figure, axes = plt.subplots(1, len(records), figsize=(16, 5.5), sharex=True, sharey=True,
                               layout="constrained")
    for axis, record in zip(axes, records):
        with np.load(directory / record["grids"][extent]) as grid:
            x, y, values = grid["x"], grid["y"], grid["values"]
        image = axis.pcolormesh(x, y, np.ma.masked_less_equal(values.T, 0), shading="nearest",
                               cmap="Blues", norm=LogNorm(vmin=1, vmax=max(2, vmax)), rasterized=True)
        g, r = record["generators"], record["relations"]
        axis.set(title=f"{record['n_points']:,} points" + (" (full)" if record["full"] else " (sample)") +
                       f"\n{g:,} generators + {r:,} relations",
                 xlabel="Radius (original spatial units)", xlim=(0, x[-1]), ylim=(-1.02, 0.02))
        axis.tick_params(labelsize=9)
    axes[0].set_ylabel("Negative normalized log KDE")
    colorbar = figure.colorbar(image, ax=axes, shrink=0.85, label=r"$\dim H_1$ (logarithmic colour scale)")
    colorbar.ax.yaxis.set_major_formatter(ScalarFormatter())
    figure.suptitle(f"{dataset} · Gaussian KDE bandwidth 120 · " +
                   ("full radius range" if extent == "full" else "detail: radius 0–400"), fontsize=15)
    figure.get_layout_engine().set(rect=(0, 0.08, 1, 0.92))
    figure.text(0.5, 0.025, f"Nested samples, seed {seed} · KDE refitted per sample · density min–max normalized per cloud\n"
                "Shared axes and colour scale · white = zero · exact dimensions at 1000 × 700 sampled coordinates",
                ha="center", fontsize=9)
    for suffix in ("png", "svg"):
        figure.savefig(directory / f"hilbert_comparison_{extent}.{suffix}", dpi=180, facecolor="white")
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[5120, 10240])
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--dataset", choices=("LargeHypoxicRegion", "LargeHypoxicRegion2"), default="LargeHypoxicRegion")
    parser.add_argument("--manifest", type=Path, default=DATA / "manifest.csv")
    parser.add_argument("--function-delaunay", type=Path, default=ROOT.parent / "function_delaunay/build/main")
    parser.add_argument("--renderer", type=Path, default=ROOT / "build/experiment_hilbert")
    parser.add_argument("--skip-hilbert-plots", action="store_true", help="Prepare point sets and H1 modules without rendering Hilbert grids")
    parser.add_argument("--output-dir", type=Path, default=DATA / "hypoxic_region1_subsamples_5120_10240_seed42")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if output == args.manifest.parent.resolve():
        parser.error("Choose a separate bundle; the shared inputs must remain fixed")
    output.mkdir(parents=True, exist_ok=True)
    with args.manifest.open(newline="") as stream:
        full = next(row for row in csv.DictReader(stream) if row["dataset"] == args.dataset and row["homology"] == "1")
    if (float(full["kde_bandwidth"]) != HYPOXIC_BANDWIDTH or full.get("density_transform") != "log"
            or full.get("spatial_units") != "original"):
        raise ValueError(f"Expected {args.dataset} with log KDE, h=120 and original spatial units; prepare a matching full reference first")
    source_csv = (args.manifest.parent / full["source"]).resolve()
    with source_csv.open(newline="") as stream:
        points = np.unique(np.array([[float(row["x"]), float(row["y"])] for row in csv.DictReader(stream)]), axis=0)
    full_points = args.manifest.parent / full["pointset"]
    full_scc = args.manifest.parent / full["scc"]
    if digest(full_points) != full["pointset_sha256"] or digest(full_scc) != full["scc_sha256"]:
        raise ValueError("The full reference input differs from its manifest")
    if not np.array_equal(points, np.loadtxt(full_points)[:, :2]):
        raise ValueError("The source CSV's unique points differ from the full reference cloud")
    selections = nested_indices(len(points), args.sizes, args.seed)
    config = dict(source=os.path.relpath(source_csv, output), source_sha256=digest(source_csv), full_points=len(points),
                  full_pointset_sha256=full["pointset_sha256"], full_scc_sha256=full["scc_sha256"],
                  sizes=sorted(args.sizes), seed=args.seed, nested=True, parameters=2, homology=1,
                  bandwidth=HYPOXIC_BANDWIDTH, spatial_units="original", kde_refitted_per_sample=True,
                  density="-(log(KDE)-min(log(KDE)))/(max(log(KDE))-min(log(KDE)))",
                  kde_includes_self=True, density_normalization="independent min-max per cloud",
                  generator_sha256=digest(args.function_delaunay),
                  renderer_sha256=None if args.skip_hilbert_plots else digest(args.renderer))
    if args.dataset != "LargeHypoxicRegion":
        config['dataset'] = args.dataset
    settings = output / "settings.json"
    if settings.exists() and json.loads(settings.read_text()) != config:
        raise ValueError("Bundle settings changed; choose a fresh output directory")
    settings.write_text(json.dumps(config, indent=2) + "\n")
    with input_lock(output, writing=True):
        rows = []
        for n, indices in selections.items():
            name = f"{args.dataset}_subsample_{n}"
            pointset = Path("point-sets/immuno") / f"{name}.txt"
            scc = Path("presentations/immuno") / f"{name}_H1.scc"
            (output / pointset).parent.mkdir(parents=True, exist_ok=True)
            (output / scc).parent.mkdir(parents=True, exist_ok=True)
            np.save(output / f"{name}_indices.npy", indices)
            data, _, _, _ = with_codensity(points[indices], HYPOXIC_BANDWIDTH,
                                           log_density=True, normalize_coordinates=False)
            np.savetxt(output / pointset, data, fmt="%.17g")
            start = time.perf_counter()
            command = [str(args.function_delaunay.resolve()), "--minpres", "1", "--no-delaunay-compare",
                       str(output / pointset), str(output / scc)]
            with (output / f"{name}_generation.log").open("w") as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=1200, check=True)
            g, r, _ = presentation_info(output / scc)
            row = dict(full, source=os.path.relpath(source_csv, output), dataset=name, target_points=n, n_points=n, seed=1, rng_seed=args.seed,
                       pointset=pointset.as_posix(), pointset_sha256=digest(output / pointset),
                       scc=scc.as_posix(), scc_sha256=digest(output / scc),
                       kde_method="exact" if n <= KDE_EXACT_LIMIT else "tree",
                       kde_tree_rtol=KDE_TREE_RTOL if n > KDE_EXACT_LIMIT else "",
                       generator_sha256=config['generator_sha256'],
                       delaunay_seconds=time.perf_counter()-start, generation_status="ok", error="")
            rows.append(row)
            write_manifest(output / "manifest.csv", rows)
            print(f"GENERATED {n} points: {g} generators + {r} relations = n {g+r}", flush=True)
        for key in ("pointset", "scc"):
            target = output / full[key]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(args.manifest.parent / full[key], target)
        rows.append(dict(full, source=os.path.relpath(source_csv, output)))
        write_manifest(output / "manifest.csv", rows)
        if args.skip_hilbert_plots:
            print(f"COMPLETE: {len(rows)} point sets and H1 modules in {output}", flush=True)
            return
        radius_max = max(max(float(line.split()[0]) for line in (output / row["scc"]).read_text().splitlines()[3:]
                             if line.strip()) for row in rows) * 1.05
        records, maximum = [], 1
        for row in rows:
            g, r, _ = presentation_info(output / row["scc"])
            record = dict(dataset=row["dataset"], n_points=int(row["n_points"]), generators=g, relations=r,
                          n=g+r, full=row["dataset"] == args.dataset, grids={}, metrics={})
            pictures = output / "pictures"
            pictures.mkdir(exist_ok=True)
            for extent, xmax in (("full", radius_max), ("zoom", 400)):
                stem = f"{row['dataset']}_{extent}"
                grid_json, png = pictures / (stem + ".json"), pictures / (stem + ".png")
                command = [str(args.renderer.resolve()), str(output / row["scc"]), str(png),
                           "Radius (original units)", "Negative normalized log KDE", str(xmax), str(grid_json)]
                result = subprocess.run(command, capture_output=True, text=True, timeout=180, check=True)
                metrics = json.loads(result.stdout)
                grid = json.loads(grid_json.read_text())
                packed = pictures / (stem + ".npz")
                np.savez_compressed(packed, x=grid["x"], y=grid["y"], values=np.asarray(grid["values"], dtype=np.int32))
                grid_json.unlink()
                record["grids"][extent] = packed.relative_to(output).as_posix()
                record["metrics"][extent] = metrics
                maximum = max(maximum, metrics["sampled_max_dimension"])
            records.append(record)
            print(f"RENDERED {record['n_points']} points", flush=True)
        for extent in ("full", "zoom"):
            compare_grids(records, output, extent, maximum, dataset=args.dataset, seed=args.seed)
        (output / "modules.json").write_text(json.dumps(records, indent=2) + "\n")
        print(f"COMPLETE: {output}", flush=True)


if __name__ == "__main__":
    main()
