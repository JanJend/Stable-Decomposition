"""Shared CLI execution, provenance, resume, and reporting for paper experiments."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
import datetime
import fcntl
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time

from . import DATA, HERE, ROOT, input_lock
from .inputs import benchmark_samples
from .runtime import digest
from .scaling import LEGACY_SWITCHES as SWITCHES, BENCHMARK_SWITCHES, presentation_info
from .paper_tables import VARIANTS, CUMULATIVE_CONFIGS, write_reports
from .generator_options import COUNT_DEFAULTS, STAGE_SWITCHES, STAGE_ALIASES, generator_flags

PAPER_PROTOCOL = "lopper-paper-table-v3"

def column_storage(pruning):
    help_text = subprocess.run([str(pruning), "--help"], check=True, capture_output=True,
                               text=True, timeout=10).stdout
    match = re.search(r"^Column storage: (compact|vector)$", help_text, re.MULTILINE)
    if not match:
        raise ValueError(f"Rebuild {pruning}: its --help does not identify column storage")
    return match[1]


def benchmark_clock():
    """Match libc++ steady_clock on macOS, including time spent suspended."""
    return time.clock_gettime(time.CLOCK_MONOTONIC_RAW) if sys.platform == "darwin" else time.monotonic()


def relation_reducer_policy(pruning):
    help_text = subprocess.run([str(pruning), '--help'], check=True, capture_output=True,
                               text=True, timeout=10).stdout
    match = re.search(r'^Relation reducers: (cached|streamed/bounded)$', help_text, re.MULTILINE)
    return match[1] if match else 'cached (legacy executable)'


def _execute_legacy(pruning, scc, epsilon, variant, timeout, memory_mb, expected_storage=None, composition_options=None,
            enabled_switches=None, extra_flags=(), log_path=None, hom_algorithm="optimised"):
    # Explicitly select optional improvements for one-at-a-time comparisons,
    # keeping the unconditional improvements active.
    enabled = set(SWITCHES) - {"full-end-space"} if variant == "all-optimizations" else (
        set(STAGE_SWITCHES) if composition_options is not None else {variant})
    if enabled_switches is not None:
        enabled = set(enabled_switches)
        if enabled - set(SWITCHES):
            raise ValueError("Unknown optimization switches")
    enabled = {STAGE_ALIASES.get(name, name) for name in enabled}
    groups = set(STAGE_SWITCHES)
    flags = ["--no-" + name for name in SWITCHES
             if name != "full-end-space" and name not in enabled and name not in groups]
    if "update-i-target" in enabled:
        flags.append("--update-i-target")
    budgets = dict(COUNT_DEFAULTS, **{STAGE_ALIASES.get(name, name): value
                                    for name, value in (composition_options or {}).items()})
    if composition_options is None and variant != "all-optimizations":
        budgets["composition-nilpotent-rounds"] = 8 if "nilpotent-products" in enabled else 0
        budgets["composition-orbit-rounds"] = 12 if "broad-action-generators" in enabled else 0
    budgets.update({name: int(name in enabled and budgets.get(name, True)) for name in STAGE_SWITCHES})
    flags.extend(generator_flags(budgets))
    if "full-end-space" in enabled:
        flags.append("--full-end-space")
    flags.append("--hom-algorithm=" + hom_algorithm)
    # Keep the historical controlled comparisons' serial constraint/image groups.
    help_text = subprocess.run([str(pruning), "--help"], capture_output=True,
                               text=True, check=True, timeout=10).stdout
    if "--no-parallel-i" in help_text:
        flags.extend(("--no-parallel-i", "--no-parallel-k"))
    if "--no-amortize-i-reductions" in help_text and (variant != "all-optimizations" or enabled_switches is not None):
        flags.append("--no-amortize-i-reductions")
    epsilon_flags = (["--epsilon-vector", *(repr(value) for value in epsilon)]
                     if isinstance(epsilon, (tuple, list)) else ["--epsilon", repr(epsilon)])
    command = [str(pruning), str(scc), *epsilon_flags, "--profile", "--no-output",
               "--memory-limit-mb", str(memory_mb), *flags, *extra_flags]
    start = benchmark_clock()
    with (Path(log_path).open("w+b") if log_path else tempfile.TemporaryFile(mode="w+b")) as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
        status = "error"
        try:
            while True:
                remaining = timeout - (benchmark_clock() - start)
                if remaining <= 0:
                    process.kill()
                    process.wait()
                    status = "timeout"
                    break
                try:
                    process.wait(timeout=min(30, remaining))
                    status = ("ok" if process.returncode == 0 else "memory_limit" if process.returncode == 75
                              else "killed_sigkill" if process.returncode == -9 else "error")
                    break
                except subprocess.TimeoutExpired:
                    print(f"RUNNING {scc.stem} {variant}: {benchmark_clock()-start:.0f}/{timeout:g}s", flush=True)
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()
        elapsed = benchmark_clock() - start
        log.seek(0, os.SEEK_END)
        log.seek(max(0, log.tell() - 65536))
        output = log.read().decode(errors="replace")
    result = dict(status=status, process_seconds=elapsed, returncode=process.returncode,
                  command=command, error="")
    if status == "ok":
        total = re.search(r"^Total\s+1\s+([0-9.]+)\s*$", output, re.MULTILINE)
        iterations = re.search(r"I iterations: (\d+); K iterations: (\d+)", output)
        options = re.search(r"Module pruning options \(0=off, 1=on\):([^\n]+)", output)
        storage = re.search(r"^Column storage: (compact|vector)$", output, re.MULTILINE)
        expected = {name.replace("-", "_"): int(name in enabled) for name in SWITCHES}
        if "sole parallelism control" in help_text:
            workers = int(extra_flags[extra_flags.index("--threads") + 1]) if "--threads" in extra_flags else 1
            expected.update(threads=workers,
                            parallel_i=int(workers > 1 and "update-i-target" not in enabled),
                            parallel_k=int(workers > 1))
        # New workers report effective stages: the historical Orbit row with
        # zero rounds is off, even when its compatibility group is selected.
        effective_stages = {}
        if "--nilpotent-certificates" in help_text:
            common = budgets["composition-nilpotent-pair-visits"] and budgets["composition-nilpotent-product-terms"]
            old_caps = "--composition-products" in help_text or "--composition-nilpotent-products" in help_text
            old_products = budgets.get("composition-nilpotent-products", 262144)
            effective_stages = {
                "nilpotent-certificates": int(bool(budgets["nilpotent-certificates"]
                    and budgets["composition-certificate-visits"] and budgets["composition-nilpotent-product-terms"]
                    and (not old_caps or (common and old_products >= 2)))),
                "nilpotent-products": int(bool(common
                    and budgets["nilpotent-products"]
                    and budgets["composition-nilpotent-rounds"] and (not old_caps or old_products >= 2)
                    and budgets["composition-nilpotent-pair-visits"] >= 2)),
                "structured-action-generators": int(bool(common and budgets["structured-action-generators"]
                    and budgets["composition-nilpotent-seeds"]
                    and (not old_caps or (old_products and budgets.get("composition-nilpotent-seed-basis", 64)))
                    and budgets["composition-nilpotent-seed-terms"])),
                "broad-action-generators": int(bool(budgets["broad-action-generators"]
                    and budgets["composition-orbit-rounds"] and budgets["composition-orbit-seed-terms"]
                    and budgets["composition-orbit-product-terms"]))}
            expected.update({name.replace("-", "_"): value for name, value in effective_stages.items()})
        algorithm = re.search(r"hom_algorithm=([\w-]+)", options[1]) if options else None
        expected_algorithm = hom_algorithm
        actual = dict((name, int(value)) for name, value in re.findall(r"(\w+)=(\d+)", options[1]) if name in expected) if options else {}
        search = re.search(r"^Composition generator search:([^\n]+)", output, re.MULTILINE)
        actual_search = dict(re.findall(r"([\w-]+)=([^\s]+)", search[1])) if search else {}
        search_matches = composition_options is None or all(
            actual_search.get(name) == str(effective_stages.get(name, value))
            for name, value in composition_options.items())
        if (not search_matches or not total or not iterations or actual != expected or not algorithm or
                algorithm[1] != expected_algorithm or not storage or
                (expected_storage is not None and storage[1] != expected_storage)):
            result.update(status="error", error="Missing profile or unexpected optimization switches/column storage: " + output[-2000:])
        else:
            result.update(pruning_seconds=float(total[1]), i_iterations=int(iterations[1]),
                          k_iterations=int(iterations[2]), column_storage=storage[1],
                          generator_settings=actual_search,
                          module_settings=dict(re.findall(r"(\w+)=([^\s]+)", options[1])))
            maps = re.search(r"Initial (?:Hom quotient|full Hom basis): (\d+); I maps: (\d+); K maps: (\d+)", output)
            if maps:
                result.update(initial_maps=int(maps[1]), i_maps=int(maps[2]), k_maps=int(maps[3]))
    else:
        result["error"] = output[-2000:]
    return result


def execute(pruning, scc, epsilon, variant, timeout, memory_mb, expected_storage=None, composition_options=None,
            enabled_switches=None, extra_flags=(), log_path=None, hom_algorithm="optimised", stop_event=None):
    """Current named-switch protocol; legacy replay remains explicitly separate."""
    production = variant == "production"
    if not production and ((variant != "baseline" and variant not in BENCHMARK_SWITCHES)
            or (enabled_switches is not None and set(enabled_switches) - set(BENCHMARK_SWITCHES))):
        return _execute_legacy(pruning, scc, epsilon, variant, timeout, memory_mb, expected_storage,
                               composition_options, enabled_switches, extra_flags, log_path, hom_algorithm)
    enabled = set(enabled_switches if enabled_switches is not None else ([] if variant in ("baseline", "production") else [variant]))
    if enabled - set(BENCHMARK_SWITCHES):
        raise ValueError("Unknown lopper benchmark switch")
    flags = ["--" + ("" if name in enabled else "no-") + name
             for name in BENCHMARK_SWITCHES if name != "parallelise"]
    # Keep every unmeasured optimization fixed, including exact budget values.
    flags += ["--i-pre-int", "--k-batch", "--k-filter", "--i-reduce-batch", "--budget-scale", "--k-selection", "auto",
              "--composition-generators", "--nilpotent-reduction", "--nilpotent-sample-rounds", "0",
              "--no-nilpotent-sample", "--e0-broad-orbit-rounds", "0", "--no-e0-broad-orbit",
              "--no-orbit-scale", "--no-parallel-hom-exactness", "--hom-algorithm=" + hom_algorithm]
    if production:
        flags = []  # Use the frozen executable's actual defaults, without algorithm overrides.
    epsilon_flags = (["--epsilon-vector", *(repr(value) for value in epsilon)]
                     if isinstance(epsilon, (tuple, list)) else ["--epsilon", repr(epsilon)])
    command = [str(pruning), str(scc), *epsilon_flags, "--profile", "--no-output",
               "--memory-limit-mb", str(memory_mb), *flags, *extra_flags]
    start = benchmark_clock()
    started_utc = datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (Path(log_path).open("w+b") if log_path else tempfile.TemporaryFile(mode="w+b")) as log:
        process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
        status = "error"
        next_progress = start + 30
        try:
            while process.poll() is None:
                if stop_event is not None and stop_event.is_set():
                    process.kill()
                    process.wait()
                    status = "interrupted"
                    break
                remaining = timeout - (benchmark_clock() - start) if timeout else math.inf
                if remaining <= 0:
                    process.kill()
                    process.wait()
                    status = "timeout"
                    break
                try:
                    process.wait(timeout=min(1 if stop_event is not None else 30, remaining))
                except subprocess.TimeoutExpired:
                    if benchmark_clock() >= next_progress:
                        limit = f"{timeout:g}s" if timeout else "unlimited"
                        print(f"RUNNING {scc.stem} {variant}: {benchmark_clock()-start:.0f}s / {limit}", flush=True)
                        next_progress = benchmark_clock() + 30
            if status not in ("timeout", "interrupted"):
                status = ("ok" if process.returncode == 0 else "memory_limit" if process.returncode == 75
                          else "killed_sigkill" if process.returncode == -9 else "error")
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()
        elapsed = benchmark_clock() - start
        log.seek(0, os.SEEK_END)
        log_size = log.tell()
        log.seek(max(0, log_size - 65536))
        output = log.read().decode(errors="replace")
        if production and log_size > 65536:
            log.seek(0)  # Storage identity is printed before potentially large progress logs.
            output = log.read(65536).decode(errors="replace") + '\n' + output
    result = dict(status=status, process_seconds=elapsed, returncode=process.returncode, command=command, error="",
                  worker_pid=process.pid, started_utc=started_utc,
                  finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    if status != "ok":
        result["error"] = output[-2000:]
        return result
    total = re.search(r"^Total\s+1\s+([0-9.]+)\s*$", output, re.MULTILINE)
    iterations = re.search(r"I iterations: (\d+); K iterations: (\d+)", output)
    options = re.search(r"Module pruning options \(0=off, 1=on\):([^\n]+)", output)
    storage = re.search(r"^Column storage: (compact|vector)$", output, re.MULTILINE)
    actual = dict(re.findall(r"(\w+)=([^\s]+)", options[1])) if options else {}
    fields = {"thm32": "thm32", "q-direct": "q_direct", "proj-solve": "proj_solve", "i-target-reuse": "i_target_reuse",
              "nilpotent": "nilpotent", "e0-orbit": "e0_orbit", "restrict": "restrict_maps", "i-fast": "i_fast",
              "parallelise": "parallelise"}
    expected = {field: str(int(name in enabled)) for name, field in fields.items()}
    workers = 1
    for index, flag in enumerate(extra_flags):
        if flag in ("--threads", "--parallelise"):
            workers = int(extra_flags[index + 1])
        elif flag == "--no-parallelise":
            workers = 1
    expected.update(threads=str(workers), parallel_i=str(int(workers > 1 and "i-fast" not in enabled)),
                    parallel_k=str(int(workers > 1)), i_pre_int="1", k_batch="1", k_filter="1", i_reduce_batch="1",
                    nilpotent_products="0", broad_action_generators="0", hom_algorithm=hom_algorithm,
                    parallel_hom_exactness="0")
    if production:
        expected = dict(threads=str(workers), parallelise=str(int(workers > 1)),
                        parallel_i=str(int(workers > 1)), parallel_k=str(int(workers > 1)), i_fast="0")
    if (not total or not iterations or not storage or any(actual.get(k) != v for k, v in expected.items())
            or (expected_storage is not None and storage[1] != expected_storage)):
        result.update(status="error", error="Missing profile or unexpected named/fixed switches: " + output[-3000:])
        return result
    search = re.search(r"^Composition generator search:([^\n]+)", output, re.MULTILINE)
    result.update(pruning_seconds=float(total[1]), i_iterations=int(iterations[1]), k_iterations=int(iterations[2]),
                  column_storage=storage[1], module_settings=actual,
                  generator_settings=dict(re.findall(r"([\w-]+)=([^\s]+)", search[1])) if search else {})
    maps = re.search(r"Initial (?:Hom quotient|full Hom basis): (\d+); I maps: (\d+); K maps: (\d+)", output)
    if maps:
        result.update(initial_maps=int(maps[1]), i_maps=int(maps[2]), k_maps=int(maps[3]))
    if production:
        result['stage_seconds'] = {name.strip(): float(value) for name, value in re.findall(
            r'^([A-Za-z_0-9 /()-]+?)\s+\d+\s+([0-9.]+)\s*$', output, re.MULTILINE)}
    return result


def main(kind, *, points, epsilon_percents, repeats=3, timeout=600, memory_mb=12288,
         repeat_below=5, manifest=None, pruning=None, output_dir=None, families=None, generator_configs=None,
         cumulative=False, exclude_datasets=(), threads=12, datasets=None, all_immune=False, dry_run=False,
         serial_jobs=1, production=False, repeat_all=False):
    """Run the fixed experiment; resume matching results and preserve older runs."""
    generator_configs = generator_configs or {}
    if kind == "optimizations" and generator_configs:
        raise ValueError("The current benchmark varies only the nine named lopper switches")
    if cumulative and threads < 2:
        raise ValueError("Parallelise needs at least two workers")
    if not isinstance(serial_jobs, int) or serial_jobs < 1 or (not cumulative and serial_jobs != 1):
        raise ValueError("Concurrent serial cases require a positive serial_jobs count and cumulative mode")
    if cumulative and (kind != "optimizations" or generator_configs):
        raise ValueError("Cumulative optimizations use one fixed sequence, without separate generator sweeps")
    if kind != "optimizations" and generator_configs:
        raise ValueError("Generator sweeps belong to the optimization experiment")
    if any(name in VARIANTS or name == "all-optimizations" for name in generator_configs):
        raise ValueError("Generator sweep names must be distinct from the standard variants")
    points = sorted(set(points))
    percentages = sorted(set(epsilon_percents))
    families = sorted(set(families)) if families is not None else None
    exclude_datasets = sorted(set(exclude_datasets))
    if (kind not in ("runtime", "optimizations") or not points or any(n < 6 for n in points)
            or not percentages or any(not 0 < p <= 100 for p in percentages)
            or repeats < 1 or not isinstance(threads, int) or threads < 1 or not math.isfinite(repeat_below) or repeat_below <= 0
            or not math.isfinite(timeout) or timeout < 0 or (timeout == 0 and not production)
            or not math.isfinite(memory_mb) or memory_mb < 0):
        raise ValueError("Invalid experiment settings: check sizes, epsilons, repetitions and resource limits")
    pruning = ROOT / "build/lopper" if pruning is None else Path(pruning).resolve()
    shared_data = manifest is None
    manifest = DATA / "manifest.csv" if shared_data else Path(manifest).resolve()
    from .build import ensure_executable
    pruning = ensure_executable(pruning)
    if shared_data and not manifest.is_file() and not dry_run:
        subprocess.run([sys.executable, str(DATA / "generate_data.py")], check=True)
    if not manifest.is_file():
        raise SystemExit(f"Prepare the datasets first: python3 {DATA / 'generate_data.py'}")
    with input_lock(manifest.parent), ExitStack() as stack:
        storage = column_storage(pruning)
        if storage != "compact":
            raise SystemExit("The paper experiments use compact columns; rebuild with -DGRLINA_USE_COMPACT_COLUMNS=ON")
        binary_hash = digest(pruning)
        samples = benchmark_samples(manifest, points, families=families, datasets=datasets,
                                    all_immune=all_immune, include_large_immune=cumulative,
                                    exclude_datasets=exclude_datasets)
        seed_counts = Counter((row["family"], int(row["n_points"]), int(row["homology"])) for row in samples)
        # Check the entire selection before creating results or timing any case.
        invalid = [str(manifest.parent / row["scc"]) for row in samples
                   if row["generation_status"] == "ok" and
                   (not (manifest.parent / row["scc"]).is_file() or
                    digest(manifest.parent / row["scc"]) != row["scc_sha256"])]
        if invalid:
            raise SystemExit("Inputs missing or different from the manifest:\n" + "\n".join(invalid) +
                             "\nFinish or rerun experiments/data/generate_data.py, then rerun this benchmark. "
                             "Existing results are preserved.")
        variants = ["production" if production else "all-optimizations"] if kind == "runtime" else [*VARIANTS, *generator_configs]
        if cumulative:
            variants = list(CUMULATIVE_CONFIGS)
        config = dict(protocol=PAPER_PROTOCOL if cumulative else "global-workers-v1",
                      epsilon_scaling="per-axis-bounding-box", kind=kind, manifest=str(manifest), manifest_sha256=digest(manifest),
                      pruning=str(pruning), pruning_sha256=binary_hash, column_storage=storage,
                      relation_reducers=relation_reducer_policy(pruning),
                      epsilon_percents=percentages, repeats=repeats, repeat_below=repeat_below,
                      timeout=timeout, memory_mb=memory_mb, points=points, variants=variants,
                      machine=platform.machine(), platform=platform.platform(), python=sys.version,
                      generator_configs=generator_configs, threads=threads)
        if repeat_all:
            config['repeat_all'] = True
        if cumulative:
            config.update(cumulative=True, enabled_switches=CUMULATIVE_CONFIGS,
                          serial_jobs=serial_jobs, scheduling="serial-cases-then-isolated-parallel",
                          workers_by_variant={name: threads if name == "parallelise" else 1 for name in variants},
                          parallel_reference="i-fast",
                          fixed_settings=dict(i_pre_int=True, k_batch=True, k_filter=True, i_reduce_batch=True,
                                              budget_scale=True, k_selection="auto", hom_algorithm="optimised",
                                              parallel_hom_exactness=False),
                          composition_stage_rounds={"nilpotent-sample": 0, "e0-broad-orbit": 0},
                          inputs=[dict(dataset=row["dataset"], seed=row["seed"], homology=int(row["homology"]),
                                       n_points=int(row["n_points"]), scc=str(manifest.parent / row["scc"]),
                                       sha256=row["scc_sha256"], epsilon_vectors={str(p): [side * (p / 100) for side in
                                           presentation_info(manifest.parent / row["scc"], per_axis=True)[2]]
                                           for p in percentages}) for row in samples])
        if families is not None:
            config["families"] = families
        if kind == "runtime":
            config.update(all_immune=all_immune, datasets=sorted(set(datasets)) if datasets else None)
        if production:
            runtime_inputs = []
            for sample in samples:
                source = manifest.parent / sample['scc']
                g, r, sides = presentation_info(source, per_axis=True)
                runtime_inputs.append(dict(dataset=sample['dataset'], n_points=int(sample['n_points']),
                    scc=str(source), sha256=sample['scc_sha256'], generators=g, relations=r,
                    bounding_box_sides=list(sides), epsilon_vectors={str(p): [side*(p/100) for side in sides]
                                                              for p in percentages}))
            config.update(protocol="immune-paper-production-v1", algorithm_options="executable defaults",
                          scheduling="one process at a time; global worker budget",
                          inputs=runtime_inputs,
                          runner_sha256={str(path.relative_to(HERE)): digest(path) for path in
                              [HERE / "benchmark_runtime.py", *sorted((HERE / "support").glob("*.py"))]})
        if exclude_datasets:
            config["exclude_datasets"] = exclude_datasets
        directory = Path(output_dir).resolve() if output_dir is not None else HERE / "results" / kind
        if dry_run:
            print(json.dumps(dict(configuration=config, output_dir=str(directory),
                                  measurements_before_repeats=len(samples) * len(percentages) * len(variants)), indent=2))
            return directory
        metadata = directory / "run.json"
        if directory.exists() and any(directory.iterdir()):
            candidates = [directory, *sorted(directory.parent.glob(directory.name + "-*"), reverse=True)]
            for candidate in candidates:
                saved = candidate / "run.json"
                if saved.is_file() and json.loads(saved.read_text())["configuration"] == config:
                    directory, metadata = candidate, saved
                    print(f"Continuing saved experiment: {directory}", flush=True)
                    break
            else:
                # Keep historical measurements intact when the code or settings change.
                stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
                directory = directory.with_name(directory.name + "-" + stamp)
                metadata = directory / "run.json"
                print(f"Code/settings changed; preserving earlier results. New results: {directory}", flush=True)
        directory.mkdir(parents=True, exist_ok=True)
        run_lock = stack.enter_context((directory / ".run.lock").open("a"))
        try:
            fcntl.flock(run_lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(f"An experiment is already running in {directory}") from None
        if not metadata.exists():
            metadata.write_text(json.dumps(dict(configuration=config, created_utc=datetime.datetime.now(
                datetime.timezone.utc).isoformat(), timings="Internal pruning profile and complete process wall time; seconds",
                repetition_policy=(f"Exactly {repeats} attempts per case, regardless of earlier duration or status"
                                   if repeat_all else
                                   f"Up to {repeats}; first failures and configurations above {repeat_below:g}s get one observation")), indent=2) + "\n")
            cache = pruning.parent / "CMakeCache.txt"
            if cache.exists():
                shutil.copyfile(cache, directory / f"build-cache-{storage}.txt")
        worker = pruning
        if cumulative or production:
            worker = directory / "lopper"
            if not worker.exists():
                shutil.copy2(pruning, worker)
            if digest(worker) != binary_hash:
                raise ValueError("Frozen benchmark executable changed")
        if production:
            (directory / "inputs").mkdir(exist_ok=True)
            for sample in samples:
                source = manifest.parent / sample["scc"]
                frozen = directory / "inputs" / source.name
                if not frozen.exists():
                    shutil.copy2(source, frozen)
                if digest(frozen) != sample["scc_sha256"]:
                    raise ValueError(f"Frozen input changed: {frozen}")
                sample["scc"] = str(frozen)
            snapshot = directory / "runner"
            (snapshot / "support").mkdir(parents=True, exist_ok=True)
            for relative, checksum in config["runner_sha256"].items():
                frozen = snapshot / relative
                if not frozen.exists():
                    shutil.copy2(HERE / relative, frozen)
                if digest(frozen) != checksum:
                    raise ValueError(f"Frozen runner changed: {frozen}")
        (directory / "logs").mkdir(exist_ok=True)
        raw = directory / "observations.jsonl"
        observations = [json.loads(line) for line in raw.read_text().splitlines()] if raw.exists() else []
        grouped = {}
        for row in observations:
            grouped.setdefault((row["dataset"], row["homology"], row["epsilon_percent"], row["variant"]), []).append(row)
        repetition_note = f"exactly {repeats} attempts per case" if repeat_all else f"up to {repeats} repeats"
        print(f"{kind}: {len(samples)} inputs x {len(percentages)} epsilons x {len(variants)} configurations; "
              f"{repetition_note}. Tables: {directory}", flush=True)
        order = random.Random(0)
        cases = []
        for sample in samples:
            scc = manifest.parent / sample["scc"]
            base = {key: sample[key] for key in ("dataset", "family", "seed", "source")}
            base["rng_seed"] = sample.get("rng_seed", "")
            base.update(n_points=int(sample["n_points"]), target_points=int(sample["target_points"]),
                        homology=int(sample["homology"]), ambient_dimension=int(sample["ambient_dimension"]),
                        scc=str(scc), input_sha256=sample["scc_sha256"],
                        timeout_seconds=timeout, memory_mb=memory_mb, column_storage=storage)
            if sample["generation_status"] == "ok":
                if digest(scc) != sample["scc_sha256"]:
                    raise SystemExit(f"Input changed during the benchmark: {scc}. Existing results are preserved.")
                generators, relations, sides = presentation_info(scc, per_axis=True)
                base.update(generators=generators, relations=relations)
            for percentage in percentages:
                case = dict(base, epsilon_percent=percentage)
                if sample["generation_status"] == "ok":
                    case["epsilon"] = tuple(side * (percentage / 100) for side in sides)
                cases.append((sample, case))
        stop = threading.Event()
        report_lock = threading.Lock()
        try:
            with raw.open("a") as stream:
                def run_case(case, stage_variants):
                    sample, base = case
                    scc, percentage = Path(base["scc"]), base["epsilon_percent"]
                    generated = sample["generation_status"] == "ok"
                    for repetition in range(repeats):
                        sequence = list(stage_variants)
                        if not cumulative:
                            order.shuffle(sequence)
                            if repetition == 0:
                                sequence.sort(key=lambda variant: variant != "baseline")
                        for variant in sequence:
                            if stop.is_set():
                                return
                            key = (sample["dataset"], base["homology"], percentage, variant)
                            previous = grouped.setdefault(key, [])
                            if previous and (len(previous) >= repeats or (not repeat_all and (
                                    any(row["status"] != "ok" for row in previous)
                                    or previous[0]["pruning_seconds"] > repeat_below))):
                                continue
                            label = f"{sample['dataset']} H{base['homology']} epsilon={percentage:g}% {variant}"
                            print(f"START {label} ({len(previous)+1})", flush=True)
                            log = directory / "logs" / f"{sample['dataset']}-H{base['homology']}-eps{percentage:g}-{variant}-{len(previous)+1}.log"
                            result = (execute(worker, scc, base["epsilon"], variant, timeout, memory_mb, storage,
                                              composition_options=generator_configs.get(variant),
                                              enabled_switches=CUMULATIVE_CONFIGS[variant] if cumulative else None,
                                              log_path=log, stop_event=stop,
                                              extra_flags=["--threads", str(threads if kind == "runtime" or
                                                  variant == "parallelise" else 1)])
                                      if generated else dict(status="generation_" + sample["generation_status"], error=sample["error"]))
                            if result["status"] == "interrupted":
                                return  # Interrupted measurements are retried on resume.
                            row = dict(base, variant=variant, repetition=len(previous)+1 if generated else 0,
                                       pruning_sha256=binary_hash, log_path=str(log))
                            row.update(result)
                            with report_lock:
                                stream.write(json.dumps(row, separators=(",", ":")) + "\n")
                                stream.flush()
                                previous.append(row)
                                observations.append(row)
                                write_reports(observations, directory, kind, seed_counts=seed_counts,
                                              generator_configs=generator_configs, cumulative=cumulative,
                                              serial_jobs=serial_jobs if cumulative else None)
                                print(f"DONE {label}: {row['status']} {row.get('pruning_seconds','')} s", flush=True)

                if cumulative:
                    print(f"SERIAL PHASE: up to {serial_jobs} cases at once, one computational worker per case", flush=True)
                    with ThreadPoolExecutor(max_workers=serial_jobs) as pool:
                        futures = [pool.submit(run_case, case, variants[:-1]) for case in cases]
                        try:
                            for future in as_completed(futures):
                                future.result()
                        except BaseException:
                            stop.set()
                            for future in futures:
                                future.cancel()
                            raise
                    # The executor has joined every serial case before any 12-worker process starts.
                    print(f"PARALLEL PHASE: one case at a time with {threads} workers, IFast off", flush=True)
                    for case in cases:
                        run_case(case, ["parallelise"])
                else:
                    for case in cases:
                        run_case(case, variants)
        except KeyboardInterrupt:
            print(f"Stopped. Results saved in {directory}; rerun this script to continue.", flush=True)
            return directory
        write_reports(observations, directory, kind, seed_counts=seed_counts,
                      generator_configs=generator_configs, cumulative=cumulative,
                      serial_jobs=serial_jobs if cumulative else None)
        (directory / "completed.json").write_text(json.dumps(dict(
            completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            observations=len(observations), statuses=dict(Counter(row["status"] for row in observations))), indent=2) + "\n")
        reports = ("results.csv, fits.csv, fits.json, report.txt, runtime_and_max_iterations*.{png,svg,pdf}, "
                   if production else ("generators.csv, generators.tex, " if generator_configs else "") +
                   "table.csv, table.tex, " + ("speedups.csv, speedups.tex, " if kind == "optimizations" else "") + "summary.csv, ")
        print(f"COMPLETE: {directory}; {reports}observations.jsonl, run.json", flush=True)
        return directory
