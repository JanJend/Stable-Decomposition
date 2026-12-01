#!/usr/bin/env python3
"""Replay 640-point, 1% configurations backwards under one eight-hour deadline."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import re
import shutil
import statistics
import time

from support.runtime import measure
from support.runtime import total_budget, remaining_budget
from support import DATA, HERE, input_lock
from support.paper_tables import aggregate, average_seeds, cell, latex, write_csv
from support.runtime import digest

SOURCE = HERE / "results/optimizations-20261128T105247048719Z"
CERTIFICATES = SOURCE.with_name(SOURCE.name + "-certificates-only")
HISTORICAL_WORKER = HERE / "results/immuno_runtime_current_2026-11-28/pruning"
STEPS = [("full-end-space", "Full End"), ("baseline", "+ Quot"),
         ("single-solve-quotient", "+ Direct Q"), ("projected-preimages", "+ Proj"),
         ("reuse-target-reductions", "+ Reuse"), ("amortize-reductions", "+ Amort"),
         ("filter-k-images", "+ K filter"), ("nilpotent-certificates", "+ Certificates"),
         ("nilpotent-reduction", "+ Structured"), ("complement-orbit-generators", "+ Orbit (0)")]


def read_rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def save_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def key(row):
    return row["dataset"], row["homology"], row["epsilon_percent"], row["variant"]


def prepare(source, certificates, historical_worker, threads):
    historical = read_rows(source / "observations.jsonl")
    certificate_rows = read_rows(certificates / "observations.jsonl")
    saved = json.loads((source / "run.json").read_text())["configuration"]
    cert = json.loads((certificates / "run.json").read_text())["configuration"]
    workers = {"historical": historical_worker.resolve(), "certificates": certificates / "pruning"}
    hashes = {name: digest(path) for name, path in workers.items()}
    if hashes != {"historical": saved["pruning_sha256"], "certificates": cert["pruning_sha256"]}:
        raise ValueError("Replay workers must match the two recorded executable hashes")
    jobs = []
    for variant, label in reversed(STEPS):
        rows = [r for r in [*historical, *certificate_rows] if r["variant"] == variant
                and r["n_points"] == 640 and r["epsilon_percent"] == 1]
        by_input = {}
        for row in rows:
            by_input.setdefault(row["dataset"], row)
        if len(by_input) != 3:
            raise ValueError(f"Expected three recorded seeds for {variant}")
        reference = next(r for r in rows if r["status"] == "ok")
        # Finish the historically faster seeds first within each configuration.
        for row in sorted(by_input.values(), key=lambda r: r.get("pruning_seconds", float("inf"))):
            if digest(Path(row["scc"])) != row["input_sha256"]:
                raise ValueError(f"Input changed: {row['scc']}")
            command = list(row["command"])
            position = command.index("--epsilon-vector")
            if list(map(float, command[position+1:position+3])) != row["epsilon"]:
                raise ValueError("Saved command and recorded epsilon vector disagree")
            if "--threads" in command:
                command[command.index("--threads") + 1] = str(threads)
            else:
                command += ["--threads", str(threads)]
            worker = "certificates" if variant == "nilpotent-certificates" else "historical"
            base = {name: row[name] for name in (
                "dataset", "family", "seed", "source", "rng_seed", "n_points", "target_points",
                "homology", "ambient_dimension", "scc", "input_sha256", "memory_mb", "column_storage",
                "generators", "relations", "epsilon_percent", "epsilon", "variant")}
            jobs.append(dict(base=base, command=command, worker=worker, label=label,
                             expected_module=dict(reference["module_settings"], threads=str(threads)),
                             expected_search=reference["generator_settings"],
                             historical_status=row["status"], historical_seconds=row.get("pruning_seconds")))
    return dict(protocol="historical-reverse-timeout-replay-v1", source_run=str(source),
                certificates_run=str(certificates), source_sha256=digest(source / "observations.jsonl"),
                certificates_sha256=digest(certificates / "observations.jsonl"), threads=threads,
                workers={name: str(path) for name, path in workers.items()}, worker_hashes=hashes,
                jobs=jobs), [*historical, *certificate_rows]


def parse_profile(path, job, process_seconds):
    output = path.read_text(errors="replace")
    total = re.search(r"^Total\s+1\s+([0-9.]+)\s*$", output, re.MULTILINE)
    module = re.search(r"Module pruning options \(0=off, 1=on\):([^\n]+)", output)
    search = re.search(r"^Composition generator search:([^\n]+)", output, re.MULTILINE)
    settings = dict(re.findall(r"(\w+)=([^\s]+)", module[1])) if module else {}
    generator = dict(re.findall(r"([\w-]+)=([^\s]+)", search[1])) if search else {}
    if (not total or any(settings.get(k) != v for k, v in job["expected_module"].items())
            or any(generator.get(k) != v for k, v in job["expected_search"].items())
            or "Column storage: " + job["base"]["column_storage"] not in output):
        raise ValueError("Missing profile or replay settings differ from the recorded configuration")
    seconds = float(total[1])
    if seconds <= 0 or seconds > process_seconds + 1:
        raise ValueError("Invalid pruning duration")
    return dict(pruning_seconds=seconds, module_settings=settings, generator_settings=generator)


def factor(a, b):
    try:
        return f"{float(a) / float(b):.6f}"
    except (ValueError, ZeroDivisionError):
        return "n/a"


def reports(directory, config, observations, original):
    grouped = defaultdict(list)
    for row in observations:
        grouped[key(row)].append(row)
    summaries, values = [], {}
    for job in config["jobs"]:
        base = job["base"]
        rows = grouped[key(base)]
        good = [r for r in rows if r["status"] == "ok"]
        result = dict(base, attempts=len(rows), completed=len(good),
                      status="ok" if good else rows[-1]["status"] if rows else "pending",
                      pruning_seconds=statistics.median(r["pruning_seconds"] for r in good) if good else "",
                      failed_attempts=sum(r["status"] != "ok" for r in rows),
                      pruning_sha256=config["worker_hashes"][job["worker"]], threads=config["threads"])
        summaries.append(result)
        values[key(base)] = result
    write_csv(directory / "summary.csv", summaries)
    timing = dict(family="torus_gauss", n_points=640, epsilon_percent=1, threads=config["threads"])
    for variant, _ in STEPS:
        seeds = [row for row in summaries if row["variant"] == variant]
        complete = sum(row["completed"] > 0 for row in seeds)
        timing[variant + "_seconds"] = (f"{statistics.mean(row['pruning_seconds'] for row in seeds):.6f}"
            if complete == 3 else f"incomplete ({complete}/3)")
    write_csv(directory / "table.csv", [timing])
    speedups = {k: timing[k] for k in ("family", "n_points", "epsilon_percent", "threads")}
    speedups.update({current + "_speedup_factor": factor(timing[previous + "_seconds"], timing[current + "_seconds"])
                    for (previous, _), (current, _) in zip(STEPS, STEPS[1:])})
    write_csv(directory / "step_speedups.csv", [speedups])
    for filename, data, suffix, steps in (("table.tex", timing, "_seconds", STEPS),
                                         ("step_speedups.tex", speedups, "_speedup_factor", STEPS[1:])):
        headings = ["$n$", r"$\epsilon$ (\%)", *[latex(label) for _, label in steps]]
        cells = ["640", "1", *[latex(data[name + suffix]) for name, _ in steps]]
        (directory / filename).write_text("% Seconds or incremental speedup factors, as indicated by the filename.\n"
            + r"\begin{tabular}{@{}rr" + "r" * len(steps) + r"@{}}\hline" + "\n"
            + " & ".join(headings) + r"\\\hline" + "\n" + " & ".join(cells)
            + r"\\\hline\end{tabular}" + "\n")
    # Only identical thread counts may fill the historical table. Keep the raw
    # source untouched, and retain all old successes where no replay completed.
    if config["threads"] == 12:
        old = defaultdict(list)
        for row in original:
            old[key(row)].append(row)
        for case, rows in grouped.items():
            good = [r for r in rows if r["status"] == "ok"]
            if good:
                old[case] = good
        means = average_seeds([aggregate(rows) for rows in old.values()], {("torus_gauss", n, 1): 3 for n in (160, 320, 640)})
        matrix = {}
        for row in means:
            entry = matrix.setdefault((row["n_points"], row["epsilon_percent"]), dict(
                family="torus_gauss", n_points=row["n_points"], epsilon_percent=row["epsilon_percent"]))
            entry[row["variant"] + "_seconds"] = cell(row)
        write_csv(directory / "updated_historical_table.csv", [matrix[k] for k in sorted(matrix)])


def wait_for_run(directory, blocker):
    # The other launcher's held lock survives gaps between worker processes.
    with (blocker / ".launcher.lock").open("a") as lock:
        while True:
            try:
                fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
                return
            except BlockingIOError:
                save_json(directory / "status.json", dict(state="queued", waiting_for=str(blocker),
                          checked_utc=datetime.now(timezone.utc).isoformat(), budget_started=False))
                time.sleep(30)


def run(directory, config, original, seconds, wait_for=None):
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        metadata = directory / "run.json"
        config = dict(config, total_seconds=seconds, wait_for_run=str(wait_for) if wait_for else None,
                      repetition_policy="Repeat complete reverse-order passes until the shared deadline")
        if metadata.exists() and json.loads(metadata.read_text())["configuration"] != config:
            raise ValueError("Settings changed; use a fresh output directory")
        if not metadata.exists():
            save_json(metadata, dict(configuration=config, created_utc=datetime.now(timezone.utc).isoformat()))
        (directory / "logs").mkdir(exist_ok=True)
        (directory / "inputs").mkdir(exist_ok=True)
        for name, source in config["workers"].items():
            destination = directory / ("pruning-" + name)
            if not destination.exists():
                shutil.copy2(source, destination)
            if digest(destination) != config["worker_hashes"][name]:
                raise ValueError("Frozen executable changed")
        for job in config["jobs"]:
            source = Path(job["base"]["scc"])
            destination = directory / "inputs" / source.name
            if not destination.exists():
                shutil.copy2(source, destination)
            if digest(destination) != job["base"]["input_sha256"]:
                raise ValueError("Frozen input changed")
        raw = directory / "observations.jsonl"
        observations = read_rows(raw) if raw.exists() else []
        reports(directory, config, observations, original)
        if wait_for and not (directory / "budget.json").exists():
            print(f"QUEUED behind {wait_for}; eight-hour clock has not started", flush=True)
            wait_for_run(directory, wait_for)
        budget = total_budget(directory, seconds)
        print(f"STARTED: {len(config['jobs'])} cases per pass, {config['threads']} workers; deadline {budget['deadline_utc']}", flush=True)
        while remaining_budget(budget) > 0:
            index = len(observations)
            job = config["jobs"][index % len(config["jobs"]) ]
            cycle = index // len(config["jobs"]) + 1
            base = job["base"]
            log = directory / "logs" / f"observation-{index+1:04d}.log"
            command = [str(directory / ("pruning-" + job["worker"])),
                       str(directory / "inputs" / Path(base["scc"]).name), *job["command"][2:]]
            timeout = remaining_budget(budget)
            if timeout <= 0:
                break
            save_json(directory / "status.json", dict(state="running", cycle=cycle,
                      current_variant=base["variant"], dataset=base["dataset"],
                      completed_observations=len(observations), deadline_utc=budget["deadline_utc"],
                      remaining_seconds=timeout, log_path=str(log)))
            print(f"START pass {cycle}, {job['label']}, {base['dataset']}; {timeout:.0f}s left", flush=True)
            status, elapsed, error = measure(command, log, log.with_suffix(".stderr.log"), timeout, timeout_clock="elapsed")
            measured = {}
            if status == "ok":
                try:
                    measured = parse_profile(log, job, elapsed)
                except ValueError as problem:
                    status, error = "profile_error", str(problem)
            if status == "timeout":
                status = "total_timeout"
            row = dict(base, **measured, status=status, error=error, process_seconds=elapsed,
                       repetition=cycle, timeout_seconds=timeout, command=command, log_path=str(log),
                       pruning_sha256=config["worker_hashes"][job["worker"]], threads=config["threads"],
                       batch_deadline_utc=budget["deadline_utc"])
            with raw.open("a") as stream:
                stream.write(json.dumps(row) + "\n")
                stream.flush()
            observations.append(row)
            reports(directory, config, observations, original)
            print(f"DONE: {status}, {measured.get('pruning_seconds', '')} pruning seconds", flush=True)
        completion = dict(state="completed", stop_reason="shared_eight_hour_deadline",
                          completed_utc=datetime.now(timezone.utc).isoformat(), budget=budget,
                          observations=len(observations), statuses=dict(Counter(r["status"] for r in observations)))
        save_json(directory / "completed.json", completion)
        save_json(directory / "status.json", completion)
        print(f"COMPLETE: shared deadline reached; {directory}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-run", type=Path, default=SOURCE)
    parser.add_argument("--certificates-run", type=Path, default=CERTIFICATES)
    parser.add_argument("--historical-worker", type=Path, default=HISTORICAL_WORKER)
    parser.add_argument("--threads", type=int, default=12)
    parser.add_argument("--total-seconds", type=float, default=8 * 3600)
    parser.add_argument("--wait-for-run", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or not 0 < args.total_seconds <= 8 * 3600:
        parser.error("Use positive worker count and a total budget of at most eight hours")
    directory = args.output_dir.resolve()
    if any(directory == source.resolve() or source.resolve() in directory.parents
           for source in (args.source_run, args.certificates_run)):
        parser.error("Use a separate output directory")
    with input_lock(DATA):
        config, original = prepare(args.source_run.resolve(), args.certificates_run.resolve(),
                                   args.historical_worker, args.threads)
        if args.dry_run:
            print(json.dumps(dict(configuration=config, total_seconds=args.total_seconds), indent=2))
        else:
            run(directory, config, original, args.total_seconds, args.wait_for_run)


if __name__ == "__main__":
    main()
