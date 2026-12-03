"""Check the shared multi-input lopper protocol and timing report, plus resume."""
import csv
import json
from pathlib import Path
import tempfile
import threading
import time
from . import DATA, ROOT
from .paper_benchmarks import PAPER_PROTOCOL, execute, main as benchmark
from .paper_tables import CUMULATIVE_VARIANTS
from .check_optimization_case import main as check_targeted


def main():
    check_targeted()
    with tempfile.TemporaryDirectory(prefix="lopper-paper-check-") as temporary:
        directory = Path(temporary)
        with (DATA / "manifest.csv").open() as stream:
            row = next(row for row in csv.DictReader(stream) if row["dataset"] == "torus_gauss_20_1")
        row["scc"] = str((DATA / row["scc"]).resolve())
        manifest = directory / "manifest.csv"
        with manifest.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row))
            writer.writeheader(); writer.writerow(row)
        settings = dict(points=[20], epsilon_percents=[.1, .2, .3, .4, .5, .6, .7, .8], repeats=1, timeout=30, memory_mb=4096,
                        manifest=manifest, pruning=ROOT / "build/lopper", output_dir=directory / "results",
                        families=["torus_gauss"], cumulative=True, threads=12, serial_jobs=8)
        benchmark("optimizations", **settings, dry_run=True)
        assert not settings["output_dir"].exists()
        result = benchmark("optimizations", **settings)
        before = (result / "observations.jsonl").read_bytes()
        rows = [json.loads(line) for line in before.splitlines()]
        assert len(rows) == 80 and all(row["status"] == "ok" for row in rows), rows
        for epsilon in settings["epsilon_percents"]:
            assert [row["variant"] for row in rows if row["epsilon_percent"] == epsilon] == CUMULATIVE_VARIANTS
        config = json.loads((result / "run.json").read_text())["configuration"]
        assert config["protocol"] == PAPER_PROTOCOL and config["serial_jobs"] == 8
        serial = [row for row in rows if row["variant"] != "parallelise"]
        parallel = [row for row in rows if row["variant"] == "parallelise"]
        assert all(row["module_settings"]["threads"] == "1" for row in serial)
        assert all(row["module_settings"]["threads"] == "12" for row in parallel)
        assert max(row["finished_utc"] for row in serial) <= min(row["started_utc"] for row in parallel)
        assert all(a["finished_utc"] <= b["started_utc"] for a, b in zip(parallel, parallel[1:]))
        active = maximum = 0
        for _, change in sorted([(row["started_utc"], 1) for row in serial] +
                                [(row["finished_utc"], -1) for row in serial]):
            active += change
            maximum = max(maximum, active)
        assert active == 0 and 1 < maximum <= 8, maximum
        assert all(row["module_settings"]["hom_algorithm"] == "optimised" and
                   row["module_settings"]["parallel_hom_exactness"] == "0" for row in rows)
        assert (result / "lopper").is_file()
        assert all(Path(row["log_path"]).is_file() and Path(row["command"][0]) == result / "lopper" for row in rows)
        assert benchmark("optimizations", **settings) == result
        assert (result / "observations.jsonl").read_bytes() == before
        assert "Parallel" in (result / "table.tex").read_text()
        assert "8 concurrent single-worker cases" in (result / "optimization_step_impact_table.tex").read_text()
        # A stopped concurrent measurement must not keep its child alive for the process deadline.
        sleeper = directory / "sleep-worker"
        sleeper.write_text("#!/bin/sh\nexec /bin/sleep 30\n")
        sleeper.chmod(0o755)
        stop = threading.Event()
        timer = threading.Timer(.1, stop.set)
        timer.start()
        start = time.monotonic()
        cancelled = execute(sleeper, Path(row["scc"]), [.01, .01], "baseline", 20, 4096, stop_event=stop)
        timer.join()
        assert cancelled["status"] == "interrupted" and time.monotonic() - start < 3, cancelled
    print("PASS: eight serial cases, isolated 12-worker final phase, Hom settings, cancellation and resume")


if __name__ == "__main__":
    main()
