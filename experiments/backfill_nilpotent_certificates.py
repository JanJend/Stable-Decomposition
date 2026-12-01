#!/usr/bin/env python3
"""Measure the missing certificate-only column of a saved cumulative benchmark."""
import argparse
from collections import Counter
import datetime
import json
from pathlib import Path
import platform
import shutil

from support import DATA, HERE, ROOT, input_lock
from support.generator_options import HISTORICAL_COUNT_DEFAULTS as COUNT_DEFAULTS, STAGE_ALIASES
from support.paper_benchmarks import column_storage, execute
from support.paper_tables import (CUMULATIVE_CONFIGS, aggregate, average_seeds,
                                  cell, speedup_cell, write_csv)
from support.runtime import digest


SOURCE_RUN = HERE / "results/optimizations-20261128T105247048719Z"
VARIANT = "nilpotent-certificates"
HISTORICAL = "nilpotent-reduction"
PREFIX = CUMULATIVE_CONFIGS[VARIANT]


def case_key(row):
    return row["dataset"], int(row["homology"]), row["epsilon_percent"]


def prepare(source, pruning):
    """Use recorded inputs/epsilon vectors, never today's manifest selection."""
    saved = json.loads((source / "run.json").read_text())["configuration"]
    if not saved.get("cumulative") or saved.get("epsilon_scaling") != "per-axis-bounding-box":
        raise ValueError("Expected a cumulative benchmark with per-axis epsilon vectors")
    historical_prefix = set(saved["enabled_switches"][HISTORICAL]) - {HISTORICAL}
    if historical_prefix != set(PREFIX) - {VARIANT}:
        raise ValueError("The historical Nilpotent row must retain exactly the improvements through K filter")
    raw = source / "observations.jsonl"
    source_hash = digest(raw)
    original = [json.loads(line) for line in raw.read_text().splitlines()]
    groups = {}
    for row in original:
        if row["variant"] == HISTORICAL:
            groups.setdefault(case_key(row), []).append(row)
    if not groups:
        raise ValueError("No historical Nilpotent observations found")
    successful = [row for rows in groups.values() for row in rows if row["status"] == "ok"]
    settings = {(json.dumps(row["generator_settings"], sort_keys=True),
                 json.dumps(row["module_settings"], sort_keys=True)) for row in successful}
    cases = []
    for key, rows in groups.items():
        first = rows[0]
        measured = next((row for row in rows if row["status"] == "ok"), None)
        # A timed-out case has no profile. Reuse settings only when every
        # completed historical Nilpotent case reports the same settings.
        if measured is None:
            if len(settings) != 1:
                raise ValueError(f"Cannot infer historical settings for timed-out case {key}")
            measured = successful[0]
        search = measured["generator_settings"]
        stages = {STAGE_ALIASES.get(name, name): value for name, value in search.items()}
        expected = {"nilpotent-certificates": "1", "nilpotent-products": "0",
                    "structured-action-generators": "1", "broad-action-generators": "0"}
        if any(str(stages.get(name)) != value for name, value in expected.items()):
            raise ValueError(f"Historical case {key} must enable certificates/structured action only")
        options = {name: int(search[name]) for name in COUNT_DEFAULTS if name in search}
        required = set(COUNT_DEFAULTS) - {"composition-orbit-seed-basis", "composition-orbit-time-limit-ms"}
        if required - options.keys():
            raise ValueError(f"Missing historical count settings for {key}")
        options.update({"composition-orbit-seed-mode": search["composition-orbit-seed-mode"],
                        "scaled-seeds": int(search["scaled-seeds"]),
                        "nilpotent-certificates": 1, "nilpotent-products": 0,
                        "structured-action-generators": 0, "broad-action-generators": 0})
        if options["composition-nilpotent-rounds"] or options["composition-orbit-rounds"]:
            raise ValueError(f"Historical optional product/broad rounds must be zero for {key}")
        scc = Path(first["scc"])
        if not scc.is_file() or digest(scc) != first["input_sha256"]:
            raise ValueError(f"Input missing or changed: {scc}")
        if (not isinstance(first["epsilon"], list) or len(first["epsilon"]) != 2
                or any(row["epsilon"] != first["epsilon"] or row["input_sha256"] != first["input_sha256"]
                       for row in rows)):
            raise ValueError(f"Inconsistent recorded input or epsilon vector for {key}")
        if not any(case_key(row) == key and row["variant"] == "filter-k-images" for row in original):
            raise ValueError(f"Missing historical K-filter reference for {key}")
        base = {name: first[name] for name in (
            "dataset", "family", "seed", "source", "rng_seed", "n_points", "target_points", "homology",
            "ambient_dimension", "scc", "input_sha256", "timeout_seconds", "memory_mb", "column_storage",
            "generators", "relations", "epsilon_percent", "epsilon")}
        module = measured["module_settings"]
        cases.append(dict(base=base, search=options, threads=int(module["threads"]),
                          hom_algorithm=module["hom_algorithm"]))
    # This historical replay requires disabling I/K groups while keeping the
    # recorded multi-worker preparation. Use the archived worker, not a new
    # worker whose sole parallelism control intentionally couples these paths.
    import subprocess
    help_text = subprocess.run([str(pruning), "--help"], check=True, capture_output=True, text=True).stdout
    if "--no-parallel-i" not in help_text:
        raise ValueError("Historical backfill requires the archived certificate worker with its recorded grouping policy")
    storage = column_storage(pruning)
    if storage != saved["column_storage"]:
        raise ValueError("Column storage differs from the historical benchmark")
    if digest(raw) != source_hash:
        raise ValueError("The source experiment changed during preflight; retry after it stops")
    config = dict(protocol="historical-certificates-backfill-v1", source_run=str(source),
                  source_observations_sha256=source_hash, source_metadata_sha256=digest(source / "run.json"),
                  historical_pruning_sha256=saved["pruning_sha256"], pruning=str(pruning),
                  pruning_sha256=digest(pruning), repeats=saved["repeats"], repeat_below=saved["repeat_below"],
                  enabled_switches=PREFIX, cases=cases, machine=platform.machine(), platform=platform.platform())
    return config, [row for row in original if case_key(row) in groups
                    and row["variant"] in ("filter-k-images", HISTORICAL)]


def reports(observations, historical, directory, config):
    groups = {}
    for row in [*historical, *observations]:
        groups.setdefault((*case_key(row), row["variant"]), []).append(row)
    summaries = [aggregate(rows) for rows in groups.values()]
    if observations:
        write_csv(directory / "summary.csv", [row for row in summaries if row["variant"] == VARIANT])
    seeds = {(row["family"], int(row["n_points"]), int(row["homology"]), str(row["seed"]))
             for row in historical}
    seed_counts = Counter(key[:3] for key in seeds)
    for filename, rows, per_seed in (("comparison.csv", summaries, True),
                                      ("missing_column.csv", average_seeds(summaries, seed_counts), False)):
        cases = {}
        for row in rows:
            cases.setdefault((row["dataset"], int(row["n_points"]), int(row["homology"]),
                              row["epsilon_percent"]), {})[row["variant"]] = row
        table = []
        for variants in cases.values():
            first = variants[HISTORICAL]
            certificate = variants.get(VARIANT)
            entry = {key: first[key] for key in ("dataset", "family", "n_points", "homology", "epsilon_percent", "epsilon")}
            if per_seed:
                entry["seed"] = first["seed"]
            entry.update(historical_k_filter_seconds=cell(variants["filter-k-images"]),
                         **{VARIANT + "_seconds": cell(certificate) if certificate else "pending"},
                         certificate_status=certificate["status"] if certificate else "pending",
                         historical_certificates_and_structured_seconds=cell(first),
                         certificates_speedup_percent=speedup_cell(variants["filter-k-images"], certificate),
                         historical_structured_increment_speedup_percent=speedup_cell(certificate, first),
                         comparison_basis="same_executable" if config["pruning_sha256"] == config["historical_pruning_sha256"]
                         else "different_executables")
            table.append(entry)
        write_csv(directory / filename, table)


def run(source, pruning, directory, *, dry_run=False):
    source, pruning, directory = source.resolve(), pruning.resolve(), directory.resolve()
    if source == directory or source in directory.parents or directory in source.parents:
        raise ValueError("Use a separate output directory outside the historical run")
    config, historical = prepare(source, pruning)
    print(f"Certificate-only backfill: {len(config['cases'])} recorded input/epsilon cases; "
          f"up to {config['repeats']} repetitions. Output: {directory}", flush=True)
    if config["pruning_sha256"] != config["historical_pruning_sha256"]:
        print("Historical and new executables differ; comparisons are labelled different_executables.", flush=True)
    if dry_run:
        print(json.dumps(config, indent=2))
        return directory
    directory.mkdir(parents=True, exist_ok=True)
    metadata = directory / "run.json"
    if metadata.exists():
        if json.loads(metadata.read_text())["configuration"] != config:
            raise ValueError("Source, executable or settings changed; select a fresh output directory")
    elif any(directory.iterdir()):
        raise ValueError("Output directory is not empty and has no run.json; select a fresh directory")
    else:
        metadata.write_text(json.dumps(dict(configuration=config, created_utc=datetime.datetime.now(
            datetime.timezone.utc).isoformat()), indent=2) + "\n")
    # Keep the executable fixed even if the normal build is rebuilt mid-run.
    worker = directory / "pruning"
    if not worker.exists():
        shutil.copy2(pruning, worker)
    if digest(worker) != config["pruning_sha256"]:
        raise ValueError("Backfill executable changed; select a fresh output directory")
    (directory / "logs").mkdir(exist_ok=True)
    raw = directory / "observations.jsonl"
    observations = [json.loads(line) for line in raw.read_text().splitlines()] if raw.exists() else []
    reports(observations, historical, directory, config)
    try:
        for index, case in enumerate(config["cases"], 1):
            base = case["base"]
            previous = [row for row in observations if case_key(row) == case_key(base)]
            while (len(previous) < config["repeats"] and
                   (not previous or (all(row["status"] == "ok" for row in previous)
                                     and previous[0]["pruning_seconds"] <= config["repeat_below"]))):
                repetition = len(previous) + 1
                log = directory / "logs" / f"case-{index:03d}-{repetition}.log"
                print(f"START {index}/{len(config['cases'])}: {base['dataset']} "
                      f"epsilon={base['epsilon_percent']:g}% certificates only ({repetition})", flush=True)
                measured = execute(worker, Path(base["scc"]), base["epsilon"], VARIANT,
                                   base["timeout_seconds"], base["memory_mb"], base["column_storage"],
                                   composition_options=case["search"], enabled_switches=PREFIX,
                                   extra_flags=["--threads", str(case["threads"]), "--k-selection", "auto"],
                                   log_path=log, hom_algorithm=case["hom_algorithm"])
                if measured["status"] == "ok" and measured["pruning_seconds"] > measured["process_seconds"] + 1:
                    measured.update(status="timing_invalid", error="Profiler duration exceeds process wall time")
                    measured.pop("pruning_seconds")
                row = dict(base, variant=VARIANT, repetition=repetition, log_path=str(log),
                           pruning_sha256=config["pruning_sha256"], **measured)
                with raw.open("a") as stream:
                    stream.write(json.dumps(row, separators=(",", ":")) + "\n")
                    stream.flush()
                observations.append(row)
                previous.append(row)
                reports(observations, historical, directory, config)
                print(f"DONE: {row['status']} {row.get('pruning_seconds', '')} s", flush=True)
    except KeyboardInterrupt:
        print(f"Stopped; saved observations can be resumed in {directory}", flush=True)
        return directory
    (directory / "completed.json").write_text(json.dumps(dict(completed_utc=datetime.datetime.now(
        datetime.timezone.utc).isoformat(), cases=len(config["cases"]), observations=len(observations),
        statuses=dict(Counter(row["status"] for row in observations))), indent=2) + "\n")
    print(f"COMPLETE: {directory}; missing_column.csv and comparison.csv", flush=True)
    return directory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_run", type=Path, nargs="?", default=SOURCE_RUN,
                        help="Saved run directory containing run.json and observations.jsonl (default: 28 November run)")
    parser.add_argument("--pruning", type=Path, default=SOURCE_RUN.with_name(SOURCE_RUN.name + "-certificates-only") / "pruning")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--dry-run", action="store_true", help="Validate and print all cases/settings without timing them")
    args = parser.parse_args()
    output = args.output_dir or args.source_run.with_name(args.source_run.name + "-certificates-only")
    with input_lock(DATA):
        run(args.source_run, args.pruning, output, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
