#!/usr/bin/env python3
"""Append parallel I/K (Fast I off) to the frozen historical optimization table."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import shutil
import time

from support.runtime import measure
from rerun_optimization_timeouts import (HISTORICAL_WORKER, SOURCE, key, parse_profile,
                                         read_rows, save_json)
from support import DATA, input_lock
from support.paper_tables import aggregate, average_seeds, cell, write_csv
from support.runtime import digest

VARIANT = "parallel-i-k-fast-i-off"
REFERENCE = "update-i-target"


def prepare(source, worker):
    saved = json.loads((source / "run.json").read_text())["configuration"]
    if digest(worker) != saved["pruning_sha256"]:
        raise ValueError("Use the exact archived executable from the historical table")
    historical = [r for r in read_rows(source / "observations.jsonl") if r["variant"] == REFERENCE]
    groups = defaultdict(list)
    for row in historical:
        groups[key(row)].append(row)
    jobs = []
    for rows in groups.values():
        row = rows[0]
        if any(r["status"] != "ok" or r["input_sha256"] != row["input_sha256"]
               or r["epsilon"] != row["epsilon"] for r in rows):
            raise ValueError("Missing or inconsistent historical Fast I reference")
        if digest(Path(row["scc"])) != row["input_sha256"]:
            raise ValueError(f"Input changed: {row['scc']}")
        module = row["module_settings"]
        if any(module[k] != v for k, v in dict(threads="12", update_i_target="1",
                                               parallel_i="0", parallel_k="0").items()):
            raise ValueError("Historical Fast I policy differs from the intended reference")
        replacements = {"--update-i-target": "--no-update-i-target",
                        "--no-parallel-i": "--parallel-i", "--no-parallel-k": "--parallel-k"}
        if not replacements.keys() <= set(row["command"]):
            raise ValueError("Missing explicit historical policy flags")
        command = [replacements.get(arg, arg) for arg in row["command"]]
        if "--threads" in command:
            command[command.index("--threads") + 1] = "12"
        else:
            command += ["--threads", "12"]
        position = command.index("--epsilon-vector")
        if list(map(float, command[position+1:position+3])) != row["epsilon"]:
            raise ValueError("Recorded epsilon and command disagree")
        base = {k: row[k] for k in ("dataset", "family", "seed", "source", "rng_seed", "n_points",
                "target_points", "homology", "ambient_dimension", "scc", "input_sha256", "memory_mb",
                "timeout_seconds", "column_storage", "generators", "relations", "epsilon_percent", "epsilon")}
        jobs.append(dict(base=dict(base, variant=VARIANT), command=command,
                         expected_module=dict(module, update_i_target="0", parallel_i="1", parallel_k="1"),
                         expected_search=row["generator_settings"]))
    expected = {(n, e, str(s)) for n in (160, 320, 640) for e in (.1, 1.) for s in (1, 2, 3)}
    if {(j["base"]["n_points"], j["base"]["epsilon_percent"], j["base"]["seed"]) for j in jobs} != expected:
        raise ValueError("Expected the 18 original input/epsilon cases")
    return dict(protocol="historical-parallel-ik-fast-i-off-v1", source_run=str(source),
                source_sha256=digest(source / "observations.jsonl"), worker=str(worker),
                pruning_sha256=digest(worker), threads=12, repeats=saved["repeats"],
                repeat_below=saved["repeat_below"], jobs=jobs), historical


def reports(directory, observations, historical):
    groups = defaultdict(list)
    for row in [*historical, *observations]:
        groups[key(row)].append(row)
    summaries = [aggregate(rows) for rows in groups.values()]
    if observations:
        write_csv(directory / "summary.csv", [r for r in summaries if r["variant"] == VARIANT])
    means = average_seeds(summaries, {("torus_gauss", n, 1): 3 for n in (160, 320, 640)})
    table = []
    for reference in sorted((r for r in means if r["variant"] == REFERENCE),
                            key=lambda r: (r["n_points"], r["epsilon_percent"])):
        parallel = next((r for r in means if r["variant"] == VARIANT
                         and (r["n_points"], r["epsilon_percent"]) ==
                         (reference["n_points"], reference["epsilon_percent"])), None)
        complete = parallel and parallel["status"] == "ok"
        table.append(dict(n_points=reference["n_points"], epsilon_percent=reference["epsilon_percent"],
                          fast_i_seconds=cell(reference),
                          parallel_ik_seconds=cell(parallel) if parallel else "pending",
                          speedup_factor=reference["pruning_seconds"] / parallel["pruning_seconds"] if complete else "",
                          status=parallel["status"] if parallel else "pending"))
    write_csv(directory / "missing_column.csv", table)
    return table


def run(directory, config, historical, blocker):
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        config = dict(config, wait_for_run=str(blocker) if blocker else None)
        metadata = directory / "run.json"
        if metadata.exists() and json.loads(metadata.read_text())["configuration"] != config:
            raise ValueError("Configuration changed; use a fresh output directory")
        if not metadata.exists():
            save_json(metadata, dict(configuration=config, created_utc=datetime.now(timezone.utc).isoformat()))
        for folder in ("logs", "inputs"):
            (directory / folder).mkdir(exist_ok=True)
        worker = directory / "pruning"
        if not worker.exists():
            shutil.copy2(config["worker"], worker)
        if digest(worker) != config["pruning_sha256"]:
            raise ValueError("Frozen worker changed")
        for job in config["jobs"]:
            source = Path(job["base"]["scc"])
            frozen = directory / "inputs" / source.name
            if not frozen.exists():
                shutil.copy2(source, frozen)
            if digest(frozen) != job["base"]["input_sha256"]:
                raise ValueError("Frozen input changed")
        raw = directory / "observations.jsonl"
        observations = read_rows(raw) if raw.exists() else []
        reports(directory, observations, historical)
        if blocker:
            with (blocker / ".run.lock").open("r") as other:
                while True:
                    try:
                        fcntl.flock(other, fcntl.LOCK_SH | fcntl.LOCK_NB)
                        break
                    except BlockingIOError:
                        save_json(directory / "status.json", dict(state="queued", waiting_for=str(blocker),
                                  checked_utc=datetime.now(timezone.utc).isoformat(), cases=len(config["jobs"])))
                        time.sleep(30)
            if not (blocker / "completed.json").exists():
                raise ValueError("The preceding run stopped without a completion marker")
        for index, job in enumerate(config["jobs"], 1):
            base = job["base"]
            previous = [r for r in observations if key(r) == key(base)]
            while len(previous) < config["repeats"] and (not previous or
                  (all(r["status"] == "ok" for r in previous)
                   and previous[0]["pruning_seconds"] <= config["repeat_below"])):
                repetition = len(previous) + 1
                log = directory / "logs" / f"case-{index:03d}-{repetition}.log"
                command = [str(worker), str(directory / "inputs" / Path(base["scc"]).name), *job["command"][2:]]
                save_json(directory / "status.json", dict(state="running", case=index, cases=len(config["jobs"]),
                          dataset=base["dataset"], epsilon_percent=base["epsilon_percent"], repetition=repetition,
                          completed_observations=len(observations), log_path=str(log)))
                print(f"START {index}/18: {base['dataset']} epsilon={base['epsilon_percent']}%, repeat {repetition}", flush=True)
                status, elapsed, error = measure(command, log, log.with_suffix(".stderr.log"),
                                                base["timeout_seconds"], timeout_clock="elapsed")
                measured = {}
                if status == "ok":
                    try:
                        measured = parse_profile(log, job, elapsed)
                    except ValueError as problem:
                        status, error = "profile_error", str(problem)
                row = dict(base, **measured, status=status, error=error, process_seconds=elapsed,
                           repetition=repetition, command=command, log_path=str(log),
                           pruning_sha256=config["pruning_sha256"], threads=12)
                with raw.open("a") as stream:
                    stream.write(json.dumps(row) + "\n")
                    stream.flush()
                observations.append(row)
                previous.append(row)
                reports(directory, observations, historical)
                print(f"DONE {status}: {measured.get('pruning_seconds', '')} s", flush=True)
        table = reports(directory, observations, historical)
        completion = dict(state="completed", completed_utc=datetime.now(timezone.utc).isoformat(),
                          cases=len(config["jobs"]), observations=len(observations),
                          statuses=dict(Counter(r["status"] for r in observations)),
                          table_complete=all(r["status"] == "ok" for r in table))
        save_json(directory / "completed.json", completion)
        save_json(directory / "status.json", completion)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-run", type=Path, default=SOURCE)
    parser.add_argument("--historical-worker", type=Path, default=HISTORICAL_WORKER)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--wait-for-run", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    source, output = args.source_run.resolve(), args.output_dir.resolve()
    if output == source or source in output.parents or output in source.parents:
        parser.error("Use a separate output directory outside the source run")
    with input_lock(DATA):
        config, historical = prepare(source, args.historical_worker.resolve())
        if args.dry_run:
            print(json.dumps(config, indent=2))
        else:
            run(output, config, historical, args.wait_for_run.resolve() if args.wait_for_run else None)


if __name__ == "__main__":
    main()
