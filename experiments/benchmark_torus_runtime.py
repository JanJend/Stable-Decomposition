#!/usr/bin/env python3
"""Trace pruning on a Gaussian torus H1 or Gaussian-cluster H0."""
import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import time

from support.runtime import measure
from benchmark_runtime import EPSILON_PERCENTAGES, MEMORY_MB
from support import DATA, HERE, ROOT, input_lock
from support.runtime import digest
from support.generator_options import add_generator_arguments, generator_flags, generator_settings

TIMEOUT_SECONDS = 1800

STEP_COLUMNS = ("epsilon_percent", "repeat", "operation", "pass", "call", "start_seconds", "end_seconds", "seconds", "completed")
TIMING_COLUMNS = ("epsilon_percent", "repeat", "operation", "calls", "unfinished_calls", "seconds")
MAP_COLUMNS = ("epsilon_percent", "repeat", "stage", "phase", "pass", "candidates", "retained", "seconds")
ORBIT_FIELDS = ("phase", "round_limit", "seed_basis_limit", "pair_visit_limit", "time_limit_ms",
                "attempts", "pair_visits", "products", "oversized_products", "unaffordable_seeds",
                "accepted_seeds", "maps_saved", "timed_out", "seconds")
RESULT_COLUMNS = ("dataset", "n_points", "epsilon_percent", "repeat", "status", "error", "wall_seconds",
                  "pruning_seconds", "epsilon_x", "epsilon_y", "threads", "fast_i", "parallel_i", "parallel_k", "filter_k_images", "peak_rss_mb", "end_dimension",
                  "quotient_dimension", "i_maps", "k_maps", "i_iterations", "k_iterations",
                  "i_thread_budget_max", "k_thread_budget_max",
                  "k_image_columns", "k_zero_columns", "k_duplicate_columns", "k_retained_columns",
                  "output_generators", "output_relations", "composition_generators", "k_selection_disabled_after_pass", "amortize_i_reductions")


def select_input(manifest, n_points=1280, family="torus_gauss"):
    homology = {"torus_gauss": "1", "gauss_clust": "0"}[family]
    with manifest.open(newline="") as stream:
        matches = [row for row in csv.DictReader(stream)
                   if row["family"] == family and row["target_points"] == str(n_points)
                   and row["n_points"] == str(n_points) and row["homology"] == homology and row["seed"] == "1"]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one {n_points}-point {family} H{homology}, synthetic sample 1")
    sample = matches[0]
    scc = (manifest.parent / sample["scc"]).resolve()
    if sample["generation_status"] != "ok" or not scc.is_file() or digest(scc) != sample["scc_sha256"]:
        raise ValueError(f"Missing, ungenerated or modified input: {scc}")
    return dict(sample, input=str(scc))


def parse_trace(path):
    """Pair events by operation and call; retain unfinished timers after a kill."""
    steps, metrics = {}, {}
    with path.open() as stream:
        for line in stream:
            if not line.endswith("\n"):  # A killed process can leave a truncated last event.
                continue
            if line.startswith("RESULT "):
                metrics.update(json.loads(line[7:]))
            elif line.startswith("METRICS "):
                metrics.update(json.loads(line[8:]))
            elif line.startswith("STEP\t"):
                _, event, operation, iteration, call, timestamp, seconds = line.strip().split("\t")
                key = operation, int(call)
                timestamp, seconds = float(timestamp), float(seconds)
                if any(not math.isfinite(x) or x < 0 for x in (timestamp, seconds)):
                    raise ValueError("Invalid trace duration")
                if event == "start" and key not in steps:
                    steps[key] = dict(operation=operation, **{"pass": int(iteration)}, call=int(call),
                                      start_seconds=timestamp, end_seconds="", seconds="", completed=False)
                elif event == "end" and key in steps and not steps[key]["completed"]:
                    row = steps[key]
                    if timestamp < row["start_seconds"] or int(iteration) != row["pass"]:
                        raise ValueError("Inconsistent trace event")
                    row.update(end_seconds=timestamp, seconds=seconds, completed=True)
                else:
                    raise ValueError(f"Unpaired or duplicate trace event: {line.strip()}")
    return metrics, sorted(steps.values(), key=lambda row: row["start_seconds"])


def parse_map_reductions(path):
    rows = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith("MAPS\t") or not line.endswith("\n"):
                continue
            _, stage, phase, iteration, before, after, seconds = line.strip().split("\t")
            row = dict(stage=stage, phase=phase, **{"pass": int(iteration)},
                       candidates=int(before), retained=int(after), seconds=float(seconds))
            if min(row["pass"], row["candidates"], row["retained"], row["seconds"]) < 0 or not math.isfinite(row["seconds"]):
                raise ValueError("Invalid map-reduction trace")
            rows.append(row)
    return rows


def complete_result(metrics, steps):
    # Older v1 workers omit the newly added diagnostic budget fields.
    optional = {"i_thread_budget_max", "k_thread_budget_max", "composition_generators", "k_selection_disabled_after_pass", "amortize_i_reductions"}
    keys = (key for key in RESULT_COLUMNS[7:] if key not in optional or key in metrics)
    total = next((step for step in steps if step["operation"] == "total"), None)
    return (all(isinstance(metrics.get(key), (int, float)) and math.isfinite(metrics[key])
                and metrics[key] >= 0 for key in keys)
            and all(step["completed"] for step in steps)
            and total is not None and metrics["pruning_seconds"] == total["seconds"])


def aggregate_steps(steps):
    groups = {}
    for step in steps:
        key = step["epsilon_percent"], step["repeat"], step["operation"]
        row = groups.setdefault(key, dict(zip(TIMING_COLUMNS[:3], key), calls=0, unfinished_calls=0, seconds=0.0))
        row["calls" if step["completed"] else "unfinished_calls"] += 1
        if step["completed"]:
            row["seconds"] += step["seconds"]
    return list(groups.values())


def write_csv(path, columns, rows):
    temporary = path.with_suffix(".csv.tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def parse_orbit_stats(path):
    rows = []
    with path.open() as stream:
        for line in stream:
            if not line.startswith("ORBIT\t") or not line.endswith("\n"):
                continue
            values = line.strip().split("\t")[1:]
            if len(values) != len(ORBIT_FIELDS):
                raise ValueError("Invalid orbit trace")
            row = dict(zip(ORBIT_FIELDS, values))
            for name in ORBIT_FIELDS[1:]:
                row[name] = float(row[name]) if name == "seconds" else int(row[name])
                if not math.isfinite(row[name]) or row[name] < 0:
                    raise ValueError("Invalid orbit statistic")
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=int, choices=(640, 1280), default=1280)
    parser.add_argument("--family", choices=("torus_gauss", "gauss_clust"), default="torus_gauss")
    parser.add_argument("--percentages", type=float, nargs="+", default=EPSILON_PERCENTAGES)
    parser.add_argument("--repeats", type=int, default=1, help="Fresh processes per epsilon (default: 1; this is a slow input)")
    parser.add_argument("--threads", type=int, default=1, help="Global worker budget; 1 is serial (default), N > 1 enables all compatible parallel paths")
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--standard-i", action="store_true", help="Fix J per I pass (default)")
    target.add_argument("--fast-i", action="store_true", help="Refresh J per map; other parallel work follows --threads")
    parser.add_argument("--k-selection", choices=("auto", "always", "never"), default="auto",
                        help="Keep K selection only when estimated avoided update cost covers it (default: auto)")
    parser.add_argument("--scaled-orbit", action="store_true", help="Try size-dependent bounded orbit seeds and budgets")
    parser.add_argument("--composition-generators", action=argparse.BooleanOptionalAction, default=True,
                        help="Reduce map families using End_0 compositions; disable to skip the separate End_0 solve (default: on)")
    parser.add_argument("--filter-k-images", action=argparse.BooleanOptionalAction, default=True,
                        help="Filter zero/graded-duplicate K columns and batch by retained columns (default: on)")
    parser.add_argument("--amortize-i-reductions", action=argparse.BooleanOptionalAction, default=True,
                        help="Minimize I at 2x generator growth and worker-group/pass boundaries (default: on)")
    add_generator_arguments(parser)
    parser.add_argument("--timeout", type=float, default=TIMEOUT_SECONDS)
    parser.add_argument("--memory-limit-mb", type=float, default=MEMORY_MB)
    parser.add_argument("--worker", type=Path, default=ROOT / "build/pruning_torus_runtime")
    parser.add_argument("--manifest", type=Path, default=DATA / "manifest.csv")
    parser.add_argument("--output-dir", type=Path,
                        help="Default: experiments/results/{torus|gauss_clust_H0}_runtime_POINTCOUNT")
    args = parser.parse_args()
    args.parallel_i = args.threads > 1 and not args.fast_i
    args.parallel_k = args.threads > 1
    args.standard_i = not args.fast_i
    generator_options = generator_settings(args)
    if (args.repeats < 1 or args.threads < 1 or args.threads > 2147483647
            or any(not math.isfinite(p) or p < 0 for p in args.percentages)
            or not math.isfinite(args.timeout) or args.timeout <= 0
            or not math.isfinite(args.memory_limit_mb) or args.memory_limit_mb < 0):
        parser.error("Invalid percentages, repetitions, threads or resource limits")
    args.worker, args.manifest = args.worker.resolve(), args.manifest.resolve()
    if not args.worker.is_file():
        parser.error("Build first: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release "
                     "&& cmake --build build --target pruning_torus_runtime -j 2")
    help_text = subprocess.run([str(args.worker), "--help"], capture_output=True, text=True, check=True, timeout=10).stdout
    if "Torus runtime trace v1" not in help_text or "Column storage: compact" not in help_text:
        parser.error("Rebuild pruning_torus_runtime with compact columns")
    supports_scaling = "--scaled-seeds" in help_text
    supports_parallel_defaults = "--no-parallel-i" in help_text
    if "--amortize-i-reductions" not in help_text:
        args.amortize_i_reductions = False  # Archived workers minimize after every map.
    if not supports_scaling:
        generator_options["scaled-seeds"] = False  # Archived workers use fixed counts.
    if not args.manifest.is_file():
        parser.error(f"Missing shared manifest: {args.manifest}; prepare the shared data first")
    with input_lock(args.manifest.parent):
        try:
            sample = select_input(args.manifest, args.points, args.family)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        label = "torus" if args.family == "torus_gauss" else "gauss_clust_H0"
        directory = (args.output_dir or HERE / f"results/{label}_runtime_{sample['n_points']}").resolve()
        run = directory / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
        run.mkdir(parents=True)
        worker_hash = digest(args.worker)
        (run / "settings.json").write_text(json.dumps(dict(
            input=sample, manifest=str(args.manifest), manifest_sha256=digest(args.manifest),
            worker=str(args.worker), worker_sha256=worker_hash, percentages=args.percentages,
            repeats=args.repeats, threads=args.threads, timeout_seconds=args.timeout,
            memory_limit_mb=args.memory_limit_mb, platform=platform.platform(), machine=platform.machine(),
            configuration="all-optimizations; " + ("composition selection on; " if args.composition_generators else "composition selection off (no separate End_0); ") + ("parallel fixed-target I" if args.parallel_i else "standard I" if args.standard_i else "fast I") + ("; parallel K" if args.parallel_k else "; serial K") + "; optimised A-1/2; compact columns; coefficient map families; batched restrictions",
            parallel_i=args.parallel_i, parallel_k=args.parallel_k, composition_generators=args.composition_generators,
            k_selection=args.k_selection, scaled_orbit=args.scaled_orbit,
            filter_k_images=args.filter_k_images,
            amortize_i_reductions=args.amortize_i_reductions,
            generator_options=generator_options,
            epsilon_convention="per-axis bounding box; shift=2*epsilon",
            timing="Internal wall seconds, including tracing overhead; load/sort separate. "
                   "total includes basis, I/K and finalization; basis includes end0/hom_quotient/composition. "
                   "map_lifts is coefficient-family setup; active maps are lifted inside loop phases. "
                   "I/K phases overlap with multiple workers; parallel I/K operation times sum worker durations. "
                   "Nested/overlapping rows must not be added.",
        ), indent=2) + "\n")
        cache = args.worker.parent / "CMakeCache.txt"
        if cache.is_file():
            shutil.copyfile(cache, run / "CMakeCache.txt")
        results, steps, reductions, orbits, failed = [], [], [], [], False
        print(f"{sample['n_points']}-point {sample['family']} runtime trace; archive: {run}", flush=True)
        for percentage in dict.fromkeys(args.percentages):
            for repeat in range(1, args.repeats + 1):
                if digest(args.worker) != worker_hash or digest(Path(sample["input"])) != sample["scc_sha256"]:
                    raise SystemExit(f"Worker or input changed; completed observations saved in {run}")
                prefix = f"epsilon_{percentage:g}_repeat_{repeat}"
                stdout, stderr = run / (prefix + ".trace.tsv"), run / (prefix + ".stderr.txt")
                command = [str(args.worker), sample["input"], str(percentage), str(args.threads), str(args.memory_limit_mb)]
                command.append("--output-scc=" + str(run / (prefix + ".output.scc")))
                command.extend(generator_flags(generator_options, supports_scaling=supports_scaling))
                if args.standard_i:
                    command.append("--standard-i")
                elif "--fast-i" in help_text:
                    command.append("--fast-i")
                # Translate the unified worker policy only for archived workers.
                if supports_parallel_defaults:
                    command.append("--parallel-i" if args.parallel_i else "--no-parallel-i")
                    command.append("--parallel-k" if args.parallel_k else "--no-parallel-k")
                if args.k_selection != "auto":
                    command.append("--k-selection=" + args.k_selection)
                if args.scaled_orbit:
                    command.append("--scaled-orbit")
                if not args.composition_generators:
                    command.append("--no-composition-generators")
                command.append("--filter-k-images" if args.filter_k_images else "--no-filter-k-images")
                if args.amortize_i_reductions:
                    command.append("--amortize-i-reductions")
                elif "--no-amortize-i-reductions" in help_text:
                    command.append("--no-amortize-i-reductions")
                print(f"START epsilon={percentage:g}%, repeat={repeat}", flush=True)
                started = time.monotonic()
                try:
                    status, wall, error = measure(command, stdout, stderr, args.timeout)
                except KeyboardInterrupt:
                    status, wall, error = "interrupted", time.monotonic() - started, "Interrupted"
                if status == "error" and error == "Worker exited with status -9":
                    status, error = "killed_sigkill", "Worker terminated by SIGKILL; cause not reported"
                try:
                    metrics, measured_steps = parse_trace(stdout)
                    measured_reductions = parse_map_reductions(stdout)
                    measured_orbits = parse_orbit_stats(stdout)
                except (OSError, ValueError) as parse_error:
                    metrics, measured_steps, measured_reductions, measured_orbits = {}, [], [], []
                    status, error = "error", f"Invalid worker trace: {parse_error}"
                if status == "ok" and not complete_result(metrics, measured_steps):
                    status, error = "error", "Incomplete worker trace/result"
                row = dict(metrics, dataset=sample["dataset"], n_points=int(sample["n_points"]), epsilon_percent=percentage,
                           repeat=repeat, status=status, error=error, wall_seconds=wall)
                results.append(row)
                steps.extend(dict(step, epsilon_percent=percentage, repeat=repeat) for step in measured_steps)
                reductions.extend(dict(row, epsilon_percent=percentage, repeat=repeat) for row in measured_reductions)
                orbits.extend(dict(row, epsilon_percent=percentage, repeat=repeat) for row in measured_orbits)
                with (run / "observations.jsonl").open("a") as stream:
                    stream.write(json.dumps(dict(row, command=command, stdout=stdout.name, stderr=stderr.name)) + "\n")
                for name, columns, rows in (("results", RESULT_COLUMNS, results), ("steps", STEP_COLUMNS, steps),
                                            ("timings", TIMING_COLUMNS, aggregate_steps(steps)),
                                            ("homomorphism_reductions", MAP_COLUMNS, reductions),
                                            ("orbit", ("epsilon_percent", "repeat", *ORBIT_FIELDS), orbits)):
                    write_csv(run / (name + ".csv"), columns, rows)
                    shutil.copyfile(run / (name + ".csv"), directory / (name + ".csv"))
                duration = f"{metrics['pruning_seconds']:.3f}s" if "pruning_seconds" in metrics else "incomplete"
                print(f"DONE epsilon={percentage:g}%: {status}; pruning={duration}", flush=True)
                failed |= status != "ok"
                if status == "interrupted":
                    return 130
        print(f"Results: {directory}; see steps.csv, timings.csv and results.csv", flush=True)
        return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
