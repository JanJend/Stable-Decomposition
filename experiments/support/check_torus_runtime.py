"""Small worker/CSV/timeout check: python3 -m experiments.support.check_torus_runtime."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from . import DATA, HERE, ROOT
from .runtime import digest


def main(worker=None):
    sys.path.insert(0, str(HERE))
    import benchmark_torus_runtime as experiment

    assert experiment.select_input(DATA / "manifest.csv")["dataset"] == "torus_gauss_1280_1"
    assert experiment.select_input(DATA / "manifest.csv", 640)["dataset"] == "torus_gauss_640_1"
    assert experiment.select_input(DATA / "manifest.csv", 1280, "gauss_clust")["homology"] == "0"
    worker = worker or ROOT / "build/pruning_torus_runtime"
    fixture = ROOT / "test_presentations/test8.scc"
    with tempfile.TemporaryDirectory(prefix="torus-runtime-check-") as name:
        temporary = Path(name)
        results = []
        for threads in (1, 2):
            log = temporary / f"{threads}.tsv"
            with log.open("w") as stream:
                subprocess.run([str(worker), str(fixture), "10", str(threads), "512"],
                               stdout=stream, stderr=subprocess.DEVNULL, check=True, timeout=30)
            metrics, steps = experiment.parse_trace(log)
            assert steps and all(step["completed"] and step["seconds"] >= 0 for step in steps)
            total = next(step for step in steps if step["operation"] == "total")
            assert total["seconds"] == metrics["pruning_seconds"]
            assert experiment.complete_result(metrics, steps)
            assert metrics["parallel_i"] == metrics["parallel_k"] == (threads > 1) and not metrics["fast_i"]
            assert metrics["amortize_i_reductions"]
            legacy = {key: value for key, value in metrics.items() if not key.endswith("_thread_budget_max")}
            assert experiment.complete_result(legacy, steps)
            assert not experiment.complete_result(dict(metrics, i_thread_budget_max=-1), steps)
            for phase in ("i", "k"):
                assert 1 <= metrics[phase + "_thread_budget_max"] <= threads
            for phase in ("i", "k"):
                passes = {step["pass"] for step in steps if step["operation"] == phase + "_equal"}
                assert passes == set(range(1, metrics[phase + "_iterations"] + 1))
            assert {"end0", "hom_quotient", "composition", "map_lifts", "i_phase", "k_phase"} <= {
                step["operation"] for step in steps}
            reductions = experiment.parse_map_reductions(log)
            assert metrics["hom_dimension"] == metrics["quotient_dimension"] + metrics["shift_image_dimension"]
            for phase in ("I", "K"):
                count = metrics["quotient_dimension"]
                for stage in ("certificates", "lowering_products", "small_seeds", "complement_orbit"):
                    entry = next(row for row in reductions if row["stage"] == stage and row["phase"] == phase)
                    assert entry["candidates"] == count and 0 <= entry["retained"] <= count
                    count = entry["retained"]
                assert count == metrics[phase.lower() + "_maps"]
                adaptive = [row for row in reductions if row["stage"] == "adaptive" and row["phase"] == phase]
                assert [row["pass"] for row in adaptive] == list(range(1, metrics[phase.lower() + "_iterations"] + 1))
                assert all(0 <= row["retained"] <= row["candidates"] and row["seconds"] >= 0 for row in adaptive)
            results.append(metrics)
        for key in ("end_dimension", "quotient_dimension", "i_maps", "k_maps", "i_iterations",
                    "k_iterations", "output_generators", "output_relations"):
            assert results[0][key] == results[1][key], key

        # Overlapping worker calls must retain distinct start/end IDs and valid pass numbers.
        for flags in (("--no-scaled-seeds",), ("--standard-i",), ("--fast-i",),
                      ("--no-filter-k-images",), ("--no-composition-generators",),
                      ("--k-selection=always",), ("--k-selection=never",),
                      ("--amortize-i-reductions",), ("--no-amortize-i-reductions",),
                      ("--no-composition-certificates",), ("--no-composition-seeds",),
                      ("--composition-nilpotent-rounds=8", "--no-composition-lowering"),
                      ("--composition-orbit-rounds=12", "--no-complement-orbit-generators"),
                      ("--no-composition-certificates", "--no-composition-seeds"),
                      ("--amortize-i-reductions", "--fast-i"),
                      ("--scaled-orbit", "--composition-orbit-rounds=12")):
            log = temporary / ("-".join(flags).replace("--", "") + ".tsv")
            with log.open("w") as stream:
                subprocess.run([str(worker), str(fixture), "10", "8", "512", *flags],
                               stdout=stream, stderr=subprocess.DEVNULL, check=True, timeout=30)
            metrics, steps = experiment.parse_trace(log)
            assert steps and all(step["completed"] for step in steps)
            if "--k-selection=never" in flags:
                assert not any(step["operation"] == "k_adaptive_restriction" for step in steps)
            orbit = experiment.parse_orbit_stats(log)
            composition_on = "--no-composition-generators" not in flags and not (
                "--no-composition-certificates" in flags and "--no-composition-seeds" in flags)
            if composition_on:
                assert {row["phase"] for row in orbit} == {"I", "K"}
                assert all(row["attempts"] <= row["round_limit"] and
                           row["pair_visits"] <= row["pair_visit_limit"] for row in orbit)
                if "--scaled-orbit" in flags:
                    assert all(row["seed_basis_limit"] > 0 and row["time_limit_ms"] == 5000 for row in orbit)
            assert metrics["parallel_i"] == ("--fast-i" not in flags)
            assert metrics["parallel_k"]
            assert metrics["composition_generators"] == composition_on
            if "--no-complement-orbit-generators" in flags:
                assert all(row["attempts"] == 0 for row in orbit)
            reductions = experiment.parse_map_reductions(log)
            disabled_stages = {"--no-composition-certificates": "certificates",
                               "--no-composition-lowering": "lowering_products",
                               "--no-composition-seeds": "small_seeds",
                               "--no-complement-orbit-generators": "complement_orbit"}
            for flag, stage in disabled_stages.items():
                if flag in flags:
                    assert all(row["retained"] == row["candidates"]
                               for row in reductions if row["stage"] == stage)
            if not metrics["composition_generators"]:
                operations = {step["operation"] for step in steps}
                assert "hom_quotient" in operations and not {"end0", "composition"} & operations
                assert metrics["end_dimension"] == 0
                assert metrics["i_maps"] == metrics["k_maps"] == metrics["quotient_dimension"]
                assert metrics["hom_dimension"] == metrics["quotient_dimension"] + metrics["shift_image_dimension"]
                assert {row["stage"] for row in experiment.parse_map_reductions(log)} <= {"hom_quotient", "adaptive"}
            for phase in ("i", "k"):
                assert 1 <= metrics[phase + "_thread_budget_max"] <= metrics["threads"]
            assert metrics["filter_k_images"] == ("--no-filter-k-images" not in flags)
            assert metrics["k_image_columns"] == sum(metrics[key] for key in
                ("k_zero_columns", "k_duplicate_columns", "k_retained_columns"))
            assert metrics["amortize_i_reductions"] == ("--no-amortize-i-reductions" not in flags)
            assert metrics["fast_i"] == ("--fast-i" in flags)
            assert any(step["operation"] == "i_shift" for step in steps)
            for key in ("output_generators", "output_relations"):
                assert metrics[key] == results[0][key], key

        partial = temporary / "partial.tsv"
        partial.write_text('METRICS {"threads":2}\n'
                           "STEP\tstart\ttotal\t0\t1\t0\t0\n"
                           "STEP\tstart\tend0\t0\t1\t0.1\t0\n"
                           "STEP\tend\tend0\t0\t1\t1.1\t1\n"
                           "STEP\tstart\thom_quotient\t0\t1\t1.2\t0\nSTEP\tend\thom_")
        metrics, steps = experiment.parse_trace(partial)
        assert metrics == {"threads": 2} and [step["completed"] for step in steps] == [False, True, False]
        summary = experiment.aggregate_steps([dict(step, epsilon_percent=1, repeat=1) for step in steps])
        assert summary[0]["unfinished_calls"] == 1 and summary[0]["calls"] == 0
        assert summary[1]["seconds"] == 1

        # The integration manifest deliberately labels a tiny fixture as the target input.
        manifest = temporary / "manifest.csv"
        sample = dict(dataset="test-torus", family="torus_gauss", target_points=1280, n_points=1280,
                      homology=1, seed=1, generation_status="ok", scc=str(fixture), scc_sha256=digest(fixture))
        with manifest.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=sample)
            writer.writeheader()
            writer.writerow(sample)
        output = temporary / "results"
        command = [sys.executable, str(HERE / "benchmark_torus_runtime.py"), "--manifest", str(manifest),
                   "--worker", str(worker), "--output-dir", str(output), "--percentages", "10",
                   "--threads", "8", "--repeats", "2",
                   "--composition-certificate-visits", "65536", "--no-composition-generators"]
        subprocess.run(command, check=True, capture_output=True, text=True, timeout=30)
        with (output / "results.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 2 and all(row["status"] == "ok" for row in rows)
        assert all(row["composition_generators"] == "False" for row in rows)
        with (output / "steps.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert {row["repeat"] for row in rows} == {"1", "2"} and all(row["completed"] == "True" for row in rows)
        with (output / "homomorphism_reductions.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert {row["repeat"] for row in rows} == {"1", "2"}
        assert {"hom_quotient", "adaptive"} == {row["stage"] for row in rows}
        settings = json.loads(next(output.glob("*/settings.json")).read_text())
        assert settings["input"]["dataset"] == "test-torus" and settings["worker_sha256"] == digest(worker)
        assert settings["generator_options"]["composition-certificate-visits"] == 65536
        assert settings["generator_options"]["composition-nilpotent-pair-visits"] == 524288
        assert "composition-nilpotent-products" not in settings["generator_options"]
        assert "composition-nilpotent-seed-basis" not in settings["generator_options"]
        assert settings["parallel_i"] and settings["parallel_k"]
        assert not settings["composition_generators"]
        assert settings["filter_k_images"]
        assert settings["amortize_i_reductions"]
        with (output / "results.csv").open() as stream:
            assert all(row["fast_i"] == "False" for row in csv.DictReader(stream))
        per_map = temporary / "per-map-results"
        subprocess.run([*command, "--no-amortize-i-reductions", "--repeats", "1", "--output-dir", str(per_map)],
                       check=True, capture_output=True, text=True, timeout=30)
        with (per_map / "results.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 1 and rows[0]["amortize_i_reductions"] == "False" and rows[0]["status"] == "ok"
        assert not json.loads(next(per_map.glob("*/settings.json")).read_text())["amortize_i_reductions"]
        invalid = subprocess.run([str(worker), str(fixture), "10", "1", "512", "--composition-pair-visits=-1"],
                                 capture_output=True, text=True, timeout=30)
        assert invalid.returncode != 0 and "requires a nonnegative integer" in invalid.stderr
        timed_out = subprocess.run([*command, "--timeout", "0.000001"], capture_output=True, text=True, timeout=30)
        assert timed_out.returncode == 1
        with (output / "results.csv").open() as stream:
            assert all(row["status"] == "timeout" and not row["pruning_seconds"] for row in csv.DictReader(stream))
        assert len(list(output.glob("*/settings.json"))) == 2
        assert len(list(output.glob("*/*.output.scc"))) == 2
    print("PASS: exact torus/cluster selection, serial/parallel traces, pass numbers, timer reset, partial events, CSV, archives and timeouts")


if __name__ == "__main__":
    main()
