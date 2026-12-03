"""Worker subprocess handling and time budgets shared by experiments."""
from datetime import datetime, timezone
import csv
import hashlib
import json
import math
import os
import subprocess
import tempfile
import time


def digest(path):
    with path.open("rb") as stream:
        result = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(chunk)
        return result.hexdigest()


def run_worker(worker, arguments, timeout):
    start = time.perf_counter()
    metrics = {}
    status, error = "ok", ""
    # Progress can be large. Keep it in an automatically removed temporary file,
    # independently of the tiny metrics stream; include its tail only on failure.
    with tempfile.TemporaryFile(mode="w+b") as log:
        process = subprocess.Popen([str(worker), *map(str, arguments)],
                                   stdout=subprocess.PIPE, stderr=log, text=True)
        try:
            output, _ = process.communicate(timeout=timeout)
            if process.returncode:
                status = "error"
                error = f"Worker exit status {process.returncode}"
        except subprocess.TimeoutExpired:
            process.kill()
            output, _ = process.communicate()
            status, error = "timeout", f"Exceeded {timeout:g}s"
        except BaseException:
            process.kill()
            process.wait()
            raise
        if status != "ok":
            log.seek(0, os.SEEK_END)
            log.seek(max(0, log.tell() - 1000))
            error += ": " + log.read().decode(errors="replace").strip()
    for line in output.splitlines():
        if line.startswith("RESULT "):
            metrics.update(json.loads(line[7:]))
    if status == "ok" and not metrics:
        status, error = "error", "Worker produced no metrics"
    return metrics, status, time.perf_counter() - start, error




# Shared experiment process limits; these do not change pruning policies.
TIMEOUT_SECONDS = 600
MEMORY_MB = 12288

def elapsed_time():
    """Elapsed OS clock including system sleep where the platform exposes it."""
    clock_id = getattr(time, "CLOCK_BOOTTIME", getattr(time, "CLOCK_MONOTONIC", None))
    return time.clock_gettime(clock_id) if clock_id is not None else time.monotonic()


def measure(command, stdout_path, stderr_path, timeout, *, timeout_clock="awake"):
    if timeout_clock not in ("awake", "elapsed"):
        raise ValueError("Expected awake or elapsed timeout clock")
    clock = time.monotonic if timeout_clock == "awake" else elapsed_time
    start = clock()
    with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
        process = subprocess.Popen(command, stdout=stdout, stderr=stderr)
        try:
            while True:
                remaining = timeout - (clock() - start)
                if remaining <= 0:
                    process.kill()
                    process.wait()
                    return "timeout", clock() - start, f"Exceeded {timeout:g} seconds"
                try:
                    code = process.wait(timeout=min(30, remaining))
                    status = "ok" if code == 0 else "memory_limit" if code == 75 else "error"
                    return status, clock() - start, "" if code == 0 else f"Worker exited with status {code}"
                except subprocess.TimeoutExpired:
                    lines = stdout_path.read_text().splitlines()
                    print(f"  {clock()-start:.0f}s: {lines[-1] if lines else 'preparing input'}", flush=True)
        finally:
            if process.poll() is None:
                process.kill()
            process.wait()


def total_budget(directory, seconds):
    """Persist one deadline; restarting the launcher never renews its budget."""
    path = directory / "budget.json"
    if path.exists():
        budget = json.loads(path.read_text())
        if budget["seconds"] != seconds:
            raise ValueError("The saved total time budget differs")
        return budget
    now, elapsed = time.time(), elapsed_time()
    budget = dict(seconds=seconds, started_unix=now, deadline_unix=now + seconds,
                  deadline_elapsed=elapsed + seconds,
                  started_utc=datetime.fromtimestamp(now, timezone.utc).isoformat(),
                  deadline_utc=datetime.fromtimestamp(now + seconds, timezone.utc).isoformat())
    path.write_text(json.dumps(budget, indent=2) + "\n")
    return budget


def remaining_budget(budget):
    return min(budget["deadline_unix"] - time.time(), budget["deadline_elapsed"] - elapsed_time())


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


def write_csv(path, columns, rows):
    temporary = path.with_suffix(".csv.tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)
