#!/usr/bin/env python3
"""Measure only the nine named lopper switches on one input, with resumable results."""
import argparse
from collections import Counter
import csv
import datetime
import json
import math
from pathlib import Path
import shutil
import subprocess

from support import DATA, HERE, ROOT, input_lock
from support.paper_benchmarks import PAPER_PROTOCOL, column_storage, execute
from support.paper_tables import CUMULATIVE_CONFIGS, CUMULATIVE_LABELS, aggregate, latex, reference_variant, write_reports
from support.runtime import digest
from support.build import ensure_executable
from support.scaling import presentation_info

PROTOCOL = PAPER_PROTOCOL


def phases(core_only=False):
    return [dict(name=name, label=label, enabled=list(enabled), reference=reference_variant(name),
                 parallelism=name == "parallelise")
            for (name, enabled), label in zip(CUMULATIVE_CONFIGS.items(), CUMULATIVE_LABELS)]


def reports(observations, directory, config):
    write_reports(observations, directory, "optimizations", cumulative=True)
    groups = {}
    for row in observations:
        groups.setdefault(row["variant"], []).append(row)
    summaries = {name: aggregate(rows) for name, rows in groups.items()}
    entries = []
    for phase in config["phases"]:
        row, ref = summaries.get(phase["name"]), summaries.get(phase["reference"])
        seconds = row["pruning_seconds"] if row and row["status"] == "ok" else None
        cut = (100 * (1 - seconds / ref["pruning_seconds"])
               if seconds is not None and ref and ref["status"] == "ok" and ref["pruning_seconds"] > 0 else None)
        entries.append(dict(step=phase["label"], variant=phase["name"], reference=phase["reference"] or "",
                            status=row["status"] if row else "pending", pruning_seconds=seconds,
                            runtime_reduction_percent=cut, i_maps=row.get("i_maps", "") if row else "",
                            k_maps=row.get("k_maps", "") if row else ""))
    with (directory / "readable_results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(entries[0]))
        writer.writeheader()
        writer.writerows(entries)
    lines = [r"\documentclass[10pt,a4paper]{article}", r"\usepackage[T1]{fontenc}",
             r"\usepackage{lmodern,booktabs,longtable,array}", r"\usepackage[margin=21mm]{geometry}",
             r"\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}", r"\begin{document}",
             r"\section*{lopper: named optimization switches}",
             f"Input: {latex(config['dataset'])}; {config['n_points']} points. "
             f"Epsilon: {config['epsilon_percent']:g}\\% of each bounding-box side.",
             f"Recorded configurations: {len(summaries)}/{len(config['phases'])}. "
             f"Deadline: {config['timeout']:g} seconds per process; memory cap: {config['memory_mb']:g} MiB.",
             "Eight algorithm switches are added serially. Parallel compares with IFast using "
             f"{config['threads']} workers and IFast off, so fixed-target I and K both parallelise. "
             "Other optimizations are fixed at production settings. NilpotentSample and E0BroadOrbit remain off. "
             "Pruning time excludes loading and output; the deadline includes them. "
             "Historical protocols are not reused as new measurements.",
             r"\small\begin{longtable}{@{}llrrl@{}}\toprule",
             r"Step & Reference & Time (s) & Runtime cut & Status\\\midrule\endhead"]
    labels = dict(zip(CUMULATIVE_CONFIGS, CUMULATIVE_LABELS))
    for row in entries:
        sec = f"{row['pruning_seconds']:.4f}" if row['pruning_seconds'] is not None else "--"
        cut = f"{row['runtime_reduction_percent']:+.1f}\\%" if row['runtime_reduction_percent'] is not None else "--"
        lines.append(f"{row['step']} & {labels.get(row['reference'], '--')} & {sec} & {cut} & {latex(row['status'])}" + r"\\")
    lines += [r"\bottomrule\end{longtable}\normalsize", "Positive cuts mean less pruning time than the named reference. "
              "Only the completion marker certifies that all requested repeats have finished.", r"\end{document}"]
    (directory / "benchmark_results.tex").write_text("\n".join(lines) + "\n")
    if shutil.which("latexmk"):
        with (directory / "pdf_build.log").open("w") as log:
            subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "benchmark_results.tex"],
                           cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default="torus_gauss_640_1")
    parser.add_argument("--percentage", type=float, default=0.5)
    parser.add_argument("--timeout", type=float, default=1800)
    parser.add_argument("--memory-limit-mb", type=float, default=12288)
    parser.add_argument("--threads", "--parallelise", dest="threads", type=int, default=12)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--core-only", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--manifest", type=Path, default=DATA / "manifest.csv")
    parser.add_argument("--lopper", "--pruning", dest="worker", type=Path, default=ROOT / "build/lopper")
    parser.add_argument("--output-dir", type=Path, default=HERE / "results/lopper_optimizations")
    args = parser.parse_args()
    if (not math.isfinite(args.percentage) or not 0 < args.percentage <= 100
            or not math.isfinite(args.timeout) or args.timeout <= 0
            or not math.isfinite(args.memory_limit_mb) or args.memory_limit_mb < 0
            or args.threads < 2 or args.repeats < 1):
        parser.error("Require valid epsilon/resources, at least two Parallelise workers, and positive repeats")
    directory, worker = args.output_dir.resolve(), args.worker.resolve()
    worker = ensure_executable(worker)
    with input_lock(args.manifest.parent):
        with args.manifest.open() as stream:
            sample = next(row for row in csv.DictReader(stream) if row["dataset"] == args.dataset)
        scc = (args.manifest.parent / sample["scc"]).resolve()
        if sample["generation_status"] != "ok" or digest(scc) != sample["scc_sha256"]:
            raise ValueError("Input is missing or differs from its manifest")
        if column_storage(worker) != "compact":
            raise ValueError("Build lopper with compact columns")
        generators, relations, sides = presentation_info(scc, per_axis=True)
        config = dict(protocol=PROTOCOL, dataset=args.dataset, n_points=int(sample["n_points"]),
                      epsilon_percent=args.percentage, epsilon=[side * args.percentage / 100 for side in sides],
                      timeout=args.timeout, memory_mb=args.memory_limit_mb, threads=args.threads, repeats=args.repeats,
                      lopper=str(worker), lopper_sha256=digest(worker), input_sha256=digest(scc), phases=phases(),
                      fixed_settings=dict(i_pre_int=True, k_batch=True, k_filter=True, i_reduce_batch=True,
                                          budget_scale=True, k_selection="auto", hom_algorithm="optimised", parallel_hom_exactness=False,
                                          nilpotent_sample_rounds=0, e0_broad_orbit_rounds=0, orbit_scale=False))
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "logs").mkdir(exist_ok=True)
        settings = directory / "run.json"
        if settings.exists():
            if json.loads(settings.read_text())["configuration"] != config:
                raise ValueError("Changed protocol, binary, input or settings: choose a fresh output directory")
        else:
            settings.write_text(json.dumps(dict(configuration=config, created_utc=datetime.datetime.now(
                datetime.timezone.utc).isoformat()), indent=2) + "\n")
        raw = directory / "observations.jsonl"
        observations = [json.loads(line) for line in raw.read_text().splitlines()] if raw.exists() else []
        reports(observations, directory, config)
        try:
            for repetition in range(1, args.repeats + 1):
                for phase in config["phases"]:
                    previous = [row for row in observations if row["variant"] == phase["name"]]
                    if previous and (len(previous) >= repetition or previous[0]["status"] != "ok"
                                     or previous[0]["pruning_seconds"] > 5):
                        continue
                    workers = args.threads if phase["parallelism"] else 1
                    log = directory / "logs" / f"{phase['name']}-{repetition}.log"
                    print(f"START {phase['label']} ({repetition})", flush=True)
                    measured = execute(worker, scc, config["epsilon"], phase["name"], args.timeout,
                                       args.memory_limit_mb, "compact", enabled_switches=phase["enabled"],
                                       extra_flags=["--parallelise", str(workers)], log_path=log)
                    row = dict(sample, n_points=int(sample["n_points"]), target_points=int(sample["target_points"]),
                               homology=int(sample["homology"]), generators=generators, relations=relations,
                               epsilon_percent=args.percentage, epsilon=config["epsilon"], column_storage="compact",
                               variant=phase["name"], repetition=repetition, timeout_seconds=args.timeout,
                               lopper_sha256=config["lopper_sha256"], log_path=str(log))
                    row.update(measured)
                    with raw.open("a") as stream:
                        stream.write(json.dumps(row, separators=(",", ":")) + "\n")
                    observations.append(row)
                    reports(observations, directory, config)
                    print(f"DONE {phase['label']}: {row['status']} {row.get('pruning_seconds', '')} s", flush=True)
        except KeyboardInterrupt:
            print(f"Stopped; rerun to resume {directory}", flush=True)
            return
        (directory / "completed.json").write_text(json.dumps(dict(completed_utc=datetime.datetime.now(
            datetime.timezone.utc).isoformat(), cases=len(config["phases"]), observations=len(observations),
            statuses=dict(Counter(row["status"] for row in observations))), indent=2) + "\n")
        print(f"COMPLETE: {directory}", flush=True)


if __name__ == "__main__":
    main()
