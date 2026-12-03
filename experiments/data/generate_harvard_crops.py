#!/usr/bin/env python3
"""Prepare nested Harvard CRC1_097 CD45+ crops and minimal H1 presentations."""
import argparse
import os
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import time
import zipfile

import numpy as np

# Allow direct invocation from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from experiments.data.generate_data import (KDE_EXACT_LIMIT, KDE_TREE_RTOL, select_kde_bandwidth,
                           with_codensity, write_manifest)
from experiments.support import DATA, ROOT, input_lock
from experiments.support.scaling import presentation_info

SIZES = [20 * 2 ** power for power in range(14)]
SOURCE_COMMIT = "146d02f4f267c1674b1a787cb2748f7d9f2d7d77"
SOURCE_URL = f"https://github.com/labsyspharm/CRC_atlas_2022/tree/{SOURCE_COMMIT}/data_example_CRC1_097"
SOURCE_SHA256 = "3d012d37da042a5f8b599950ddab2612f7d34793708c96f274917592d43281d6"
CSV_MEMBER = "dataCRC1_097.csv"
COORDINATE_SOURCE = (f"https://github.com/labsyspharm/CRC_atlas_2022/blob/{SOURCE_COMMIT}/"
                     "CyCIF_scripts/CycIF_readwholeslide_batchV6_20210807.m#L35-L80")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_cells(archive):
    if digest(archive) != SOURCE_SHA256:
        raise ValueError("The source archive differs from the verified CRC1_097 release")
    points, source_rows = [], []
    with zipfile.ZipFile(archive) as source:
        with io.TextIOWrapper(source.open(CSV_MEMBER), newline="") as stream:
            reader = csv.DictReader(stream)
            if not {"Xt", "Yt", "CD45p"}.issubset(reader.fieldnames or []):
                raise ValueError("Expected Xt, Yt and CD45p columns")
            count = 0
            for count, row in enumerate(reader, 1):
                if row["CD45p"] == "1":
                    points.append((float(row["Xt"]), float(row["Yt"])))
                    source_rows.append(count)
    points = np.asarray(points)
    if (count != 563326 or len(points) != 187688 or not np.isfinite(points).all()
            or len(np.unique(points, axis=0)) != len(points)):
        raise ValueError("Unexpected source counts or invalid/duplicate CD45+ positions")
    return points, np.asarray(source_rows)


def crop_order(points):
    """Grow disks about the observed cell nearest the coordinate-wise median."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or not len(points) or not np.isfinite(points).all():
        raise ValueError("Expected a nonempty finite planar point cloud")
    # Resolve all distance ties by x, then y, then original row order.
    ids = np.arange(len(points))
    target_distances = np.sum((points - np.median(points, axis=0)) ** 2, axis=1)
    center = points[np.lexsort((ids, points[:, 1], points[:, 0], target_distances))[0]]
    distances = np.sum((points - center) ** 2, axis=1)
    order = np.lexsort((ids, points[:, 1], points[:, 0], distances))
    return center, order, np.sqrt(distances[order])


def bandwidth_grid(points):
    """Search 1/64 through 4 times the isotropic Scott reference width."""
    scale = np.sqrt(np.var(points, axis=0, ddof=1).mean())
    reference = float(scale * len(points) ** (-1 / 6))
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError("The crop must have positive spatial extent")
    return reference * np.geomspace(1 / 64, 4, 25)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-archive", type=Path,
                        default=DATA / "sources/harvard_crc_atlas_2022/dataCRC1_097.zip")
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    parser.add_argument("--output-dir", type=Path, default=DATA)
    parser.add_argument("--function-delaunay", type=Path, default=ROOT.parent / "function_delaunay/build/main")
    args = parser.parse_args()
    sizes = sorted(set(args.sizes))
    if not sizes or any(n not in SIZES for n in sizes):
        parser.error(f"Sizes must be 20 times a power of two, through {SIZES[-1]}")
    archive = args.source_archive.resolve()
    executable = args.function_delaunay.resolve()
    if not archive.is_file() or not executable.is_file():
        parser.error("The verified source archive and built Function-Delaunay executable are required")
    points, source_rows = read_cells(archive)
    center, order, radii = crop_order(points)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    provenance = output / "sources/harvard_crc_atlas_2022"
    provenance.mkdir(parents=True, exist_ok=True)
    config = dict(source_url=SOURCE_URL, source_commit=SOURCE_COMMIT, source_sha256=SOURCE_SHA256,
                  csv_member=CSV_MEMBER, source_cells=563326, eligible_cells=len(points), selection="CD45p == 1",
                  coordinates=["Xt", "Yt"], coordinate_units="micrometres as provided in the atlas",
                  coordinate_source=COORDINATE_SOURCE, spatial_normalization=False,
                  crop="nearest n cells to the observed cell nearest the coordinate-wise CD45+ median",
                  center=center.tolist(), ties="x, then y, then source CSV row; exact requested count",
                  sizes=sizes, nested_coordinates=True, homology=1,
                  kde="Gaussian, refitted separately on each crop, including self contributions",
                  bandwidth="maximize leave-one-out mean log density over 25 widths, 1/64 to 4 times isotropic Scott",
                  bandwidth_reference="sqrt(mean(sample coordinate variances)) * n**(-1/6)",
                  loo_queries=f"all points through {KDE_EXACT_LIMIT}; otherwise 1024 fixed seed-0 queries against all other points",
                  density="-(log(KDE)-min(log(KDE)))/(max(log(KDE))-min(log(KDE)))",
                  density_normalization="independent min-max per crop; grades are not nested",
                  generator=os.path.relpath(executable, output), generator_sha256=digest(executable))
    with input_lock(output, writing=True):
        manifest = output / "manifest.csv"
        rows = list(csv.DictReader(manifest.open(newline=""))) if manifest.exists() else []
        config["sizes"] = sorted(set(sizes) | {int(row["n_points"]) for row in rows
                                             if row["dataset"].startswith("HarvardCRC1_097_CD45_crop_")})
        (provenance / "settings.json").write_text(json.dumps(config, indent=2) + "\n")
        for n in sizes:
            name = f"HarvardCRC1_097_CD45_crop_{n}"
            selected = order[:n]
            cloud = points[selected]
            candidates = bandwidth_grid(cloud)
            print(f"SELECTING {name}: leave-one-out KDE bandwidth", flush=True)
            start = time.perf_counter()
            bandwidth, score = select_kde_bandwidth(cloud, candidates)
            selection_seconds = time.perf_counter() - start
            if bandwidth in (candidates[0], candidates[-1]):
                raise ValueError(f"{name}: selected bandwidth lies at the search boundary; extend the grid")
            data, scale, lower, bandwidth = with_codensity(
                cloud, bandwidth, log_density=True, normalize_coordinates=False)
            pointset = output / "point-sets/immuno" / f"{name}.txt"
            scc = output / "presentations/immuno" / f"{name}_H1.scc"
            row_ids = provenance / f"{name}_source_rows.txt"
            log_path = provenance / f"{name}_generation.log"
            for path in (pointset, scc):
                path.parent.mkdir(parents=True, exist_ok=True)
            np.savetxt(pointset, data, fmt="%.17g")
            np.savetxt(row_ids, source_rows[selected], fmt="%d")
            checksum = digest(pointset)
            relative = scc.relative_to(output).as_posix()
            old = next((row for row in rows if row["scc"] == relative), {})
            row = dict(dataset=name, family="immuno", distribution="external", target_points=n, n_points=n, ambient_dimension=2,
                       homology=1, source=os.path.relpath(archive, output), source_url=SOURCE_URL, source_sha256=SOURCE_SHA256,
                       source_csv_member=CSV_MEMBER, source_filter="CD45p == 1", seed="", rng_seed="",
                       source_rows=row_ids.relative_to(output).as_posix(), source_rows_sha256=digest(row_ids),
                       spatial_scale=scale, spatial_offset=json.dumps(lower.tolist()), spatial_units="original",
                       coordinate_units="micrometres", crop_center=json.dumps(center.tolist()),
                       crop_radius=float(radii[n-1]), crop_boundary_ties=int(np.count_nonzero(radii == radii[n-1])),
                       kde_bandwidth=bandwidth, kde_bandwidth_method="loo_cv" if n <= KDE_EXACT_LIMIT else "sampled_loo_cv",
                       kde_bandwidth_loo_score=score, kde_bandwidth_loo_queries=n if n <= KDE_EXACT_LIMIT else 1024,
                       kde_bandwidth_candidates=json.dumps(candidates.tolist()), kde_selection_seconds=selection_seconds,
                       kde_method="exact" if n <= KDE_EXACT_LIMIT else "tree",
                       kde_tree_rtol="" if n <= KDE_EXACT_LIMIT else KDE_TREE_RTOL, density_transform="log",
                       pointset=pointset.relative_to(output).as_posix(), pointset_sha256=checksum,
                       scc=relative, scc_sha256="", generation_status="ok", error="",
                       generator_sha256=config["generator_sha256"], generation_log=log_path.relative_to(output).as_posix())
            if (scc.exists() and old.get("pointset_sha256") == checksum
                    and old.get("generator_sha256") == config["generator_sha256"]
                    and old.get("scc_sha256") == digest(scc) and old.get("generation_status") == "ok"):
                row.update(scc_sha256=old["scc_sha256"], delaunay_seconds=old["delaunay_seconds"])
            else:
                temporary = scc.with_suffix(".pending.scc")
                command = [str(executable), "--minpres", "1", "--no-delaunay-compare", str(pointset), str(temporary)]
                print(f"GENERATING {name}: h={bandwidth:.6g}", flush=True)
                start = time.perf_counter()
                try:
                    with log_path.open("w") as log:
                        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
                    presentation_info(temporary)
                    temporary.replace(scc)
                    row["scc_sha256"] = digest(scc)
                except (OSError, ValueError, subprocess.CalledProcessError) as error:
                    row.update(generation_status="error", error=str(error))
                row["delaunay_seconds"] = time.perf_counter() - start
            if row["generation_status"] == "ok":
                g, r, _ = presentation_info(scc)
                row.update(presentation_generators=g, presentation_relations=r)
                print(f"COMPLETE {n}: {g} generators, {r} relations, h={bandwidth:.6g}", flush=True)
            rows = [item for item in rows if item["scc"] != relative] + [row]
            write_manifest(manifest, rows)
            if row["generation_status"] != "ok":
                raise RuntimeError(f"Generation failed; see {log_path}: {row['error']}")
    print(f"Prepared {len(sizes)} Harvard inputs in {output}", flush=True)


if __name__ == "__main__":
    main()
