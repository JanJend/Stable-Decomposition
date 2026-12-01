"""Real-worker check of exactly nine switches, fixed policies, reports and resume."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from . import HERE, ROOT
from .paper_tables import CUMULATIVE_CONFIGS, reference_variant
from .scaling import BENCHMARK_SWITCHES


def main():
    assert BENCHMARK_SWITCHES == ["thm32", "q-direct", "proj-solve", "i-target-reuse", "nilpotent",
                                  "e0-orbit", "restrict", "i-fast", "parallelise"]
    assert len(CUMULATIVE_CONFIGS) == 10
    assert reference_variant("parallelise") == "i-fast"
    assert "i-fast" not in CUMULATIVE_CONFIGS["parallelise"]
    with tempfile.TemporaryDirectory(prefix="lopper-case-check-") as temporary:
        directory = Path(temporary)
        command = [sys.executable, "-B", str(HERE / "benchmark_optimization_case.py"),
                   "--dataset", "torus_gauss_20_1", "--percentage", "1", "--timeout", "30",
                   "--memory-limit-mb", "4096", "--threads", "4", "--repeats", "1", "--output-dir", str(directory)]
        subprocess.run(command, cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
        before = (directory / "observations.jsonl").read_bytes()
        rows = [json.loads(line) for line in before.splitlines()]
        assert len(rows) == 10 and all(row["status"] == "ok" for row in rows), rows
        assert [row["variant"] for row in rows] == list(CUMULATIVE_CONFIGS)
        fields = {"thm32": "thm32", "q-direct": "q_direct", "proj-solve": "proj_solve", "i-target-reuse": "i_target_reuse",
                  "nilpotent": "nilpotent", "e0-orbit": "e0_orbit", "restrict": "restrict_maps", "i-fast": "i_fast",
                  "parallelise": "parallelise"}
        for row in rows:
            enabled, flags = CUMULATIVE_CONFIGS[row["variant"]], row["module_settings"]
            assert all(flags[field] == str(int(name in enabled)) for name, field in fields.items())
            assert all(flags[name] == "1" for name in ("i_pre_int", "k_batch", "k_filter", "i_reduce_batch"))
            assert flags["nilpotent_products"] == flags["broad_action_generators"] == "0"
            assert row["generator_settings"]["budget-scale"] == "1"
            assert row["generator_settings"]["orbit-scale"] == "0"
            assert flags["threads"] == ("4" if row["variant"] == "parallelise" else "1")
            if row["variant"] != "parallelise":
                assert flags["parallel_i"] == flags["parallel_k"] == "0"
            assert row["pruning_seconds"] <= row["process_seconds"] + 0.001
            assert Path(row["log_path"]).is_file()
        parallel = rows[-1]["module_settings"]
        assert parallel["parallel_i"] == parallel["parallel_k"] == "1"
        assert "nilpotent-sample_seconds" not in (directory / "table.csv").read_text()
        assert "e0-broad-orbit_seconds" not in (directory / "table.csv").read_text()
        assert (directory / "benchmark_results.pdf").is_file()
        assert "Overfull" not in (directory / "benchmark_results.log").read_text()
        assert json.loads((directory / "completed.json").read_text())["cases"] == 10
        with (directory / "readable_results.csv").open() as stream:
            report = list(csv.DictReader(stream))
        assert report[-1]["reference"] == "i-fast"
        factors = list(csv.DictReader((directory / "step_factors.csv").open()))
        assert abs(float(factors[0]["parallelise_factor"]) - rows[-2]["pruning_seconds"] / rows[-1]["pruning_seconds"]) < 1e-10
        assert all(label in (directory / "optimization_step_impact_table.tex").read_text()
                   for label in ("Thm32", "QDir", "PSolve", "Reuse", "Nilp", "E0O", "Rest", "IFast", "Parallel"))
        subprocess.run(command, cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
        assert (directory / "observations.jsonl").read_bytes() == before
        changed = subprocess.run([*command, "--threads", "3"], cwd=ROOT, capture_output=True)
        assert changed.returncode != 0 and b"fresh output directory" in changed.stderr
    print("PASS: nine requested steps, Reuse varied, all earlier stages serial, IFast off for Parallel, factors and resume")


if __name__ == "__main__":
    main()
