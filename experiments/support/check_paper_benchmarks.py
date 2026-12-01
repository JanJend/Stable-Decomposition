"""Check the shared multi-input lopper protocol and timing report, plus resume."""
import csv
import json
from pathlib import Path
import tempfile
from . import DATA, ROOT
from .paper_benchmarks import main as benchmark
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
        settings = dict(points=[20], epsilon_percents=[1], repeats=1, timeout=30, memory_mb=4096,
                        manifest=manifest, pruning=ROOT / "build/lopper", output_dir=directory / "results",
                        families=["torus_gauss"], cumulative=True, threads=4)
        result = benchmark("optimizations", **settings)
        before = (result / "observations.jsonl").read_bytes()
        rows = [json.loads(line) for line in before.splitlines()]
        assert len(rows) == 10 and all(row["status"] == "ok" for row in rows), rows
        assert [row["variant"] for row in rows] == CUMULATIVE_VARIANTS
        assert json.loads((result / "run.json").read_text())["configuration"]["protocol"] == "lopper-named-steps-v1"
        assert benchmark("optimizations", **settings) == result
        assert (result / "observations.jsonl").read_bytes() == before
        assert "Parallelise" in (result / "table.tex").read_text()
    print("PASS: shared ten-configuration sweep, per-axis epsilon, reports, provenance and resume")


if __name__ == "__main__":
    main()
