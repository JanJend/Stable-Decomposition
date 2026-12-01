"""Check exact case replay, effective switches, reports, failures and resume."""
import csv
import json
from pathlib import Path
import runpy
import sys
import tempfile
from unittest.mock import patch

from . import DATA, HERE, ROOT
from .generator_options import HISTORICAL_COUNT_DEFAULTS as COUNT_DEFAULTS
from .paper_tables import CUMULATIVE_CONFIGS
from .runtime import digest
from .scaling import presentation_info


def main():
    with patch.object(sys, "path", [str(HERE), *sys.path]):
        definitions = runpy.run_path(str(HERE / "backfill_nilpotent_certificates.py"), run_name="backfill_check")
    run, prepare = definitions["run"], definitions["prepare"]
    worker = HERE / "results/optimizations-20261128T105247048719Z-certificates-only/pruning"
    with (DATA / "manifest.csv").open() as stream:
        sample = next(row for row in csv.DictReader(stream) if row["dataset"] == "torus_gauss_20_1")
    scc = DATA / sample["scc"]
    generators, relations, _ = presentation_info(scc)
    search = {key: str(value) for key, value in COUNT_DEFAULTS.items()}
    search.update({"composition-certificates": "1", "composition-lowering": "0", "composition-seeds": "1",
                   "complement-orbit-generators": "0", "scaled-seeds": "1", "composition-orbit-seed-mode": "hybrid"})
    with tempfile.TemporaryDirectory(prefix="certificate-backfill-check-") as temporary:
        root = Path(temporary)
        source = root / "historical"
        source.mkdir()
        config = dict(cumulative=True, epsilon_scaling="per-axis-bounding-box", column_storage="compact",
                      pruning_sha256="historical-test-executable", repeats=3, repeat_below=5,
                      enabled_switches={"nilpotent-reduction": [*CUMULATIVE_CONFIGS["filter-k-images"], "nilpotent-reduction"]})
        (source / "run.json").write_text(json.dumps(dict(configuration=config)))
        original = []
        # Deliberately record vectors independently of the nominal percentages.
        # The backfill must replay them exactly rather than recompute from a manifest.
        for percentage, epsilon in ((0.1, [0.0001, 0.003]), (1.0, [0.001, 0.03])):
            base = dict(dataset=sample["dataset"], family=sample["family"], seed=sample["seed"], source="synthetic",
                        rng_seed="42", n_points=20, target_points=20, homology=1, ambient_dimension=3,
                        scc=str(scc), input_sha256=digest(scc), timeout_seconds=30, memory_mb=4096,
                        column_storage="compact", generators=generators, relations=relations,
                        epsilon_percent=percentage, epsilon=epsilon, repetition=1, process_seconds=4,
                        pruning_sha256=config["pruning_sha256"], generator_settings=search,
                        module_settings=dict(threads="2", hom_algorithm="optimised"))
            original.append(dict(base, variant="filter-k-images", status="ok", pruning_seconds=4))
            nilpotent = dict(base, variant="nilpotent-reduction", status="ok", pruning_seconds=2)
            if percentage == 1:
                nilpotent.update(status="timeout")
                for key in ("pruning_seconds", "generator_settings", "module_settings"):
                    nilpotent.pop(key)
            original.append(nilpotent)
        raw = source / "observations.jsonl"
        raw.write_text("".join(json.dumps(row) + "\n" for row in original))
        before = raw.read_bytes()
        output = root / "backfill"
        planned, _ = prepare(source, worker)
        assert len(planned["cases"]) == 2
        run(source, worker, output, dry_run=True)
        assert not output.exists()
        run(source, worker, output)
        saved = (output / "observations.jsonl").read_bytes()
        rows = [json.loads(line) for line in saved.splitlines()]
        assert len(rows) == 6 and all(row["status"] == "ok" for row in rows)
        for row in rows:
            assert row["epsilon"] == next(old["epsilon"] for old in original if old["epsilon_percent"] == row["epsilon_percent"])
            assert row["variant"] == "nilpotent-certificates"
            settings = row["generator_settings"]
            assert settings["nilpotent-certificates"] == "1"
            assert all(settings[name] == "0" for name in ("nilpotent-products", "structured-action-generators", "broad-action-generators"))
            assert settings["composition-nilpotent-rounds"] == settings["composition-orbit-rounds"] == "0"
            module = row["module_settings"]
            assert all(module[name.replace("-", "_")] == "1" for name in CUMULATIVE_CONFIGS["filter-k-images"])
            assert all(module[name] == "0" for name in ("adaptive_restriction", "update_i_target", "parallel_i", "parallel_k", "amortize_i_reductions"))
            assert module["threads"] == "2"
            assert Path(row["log_path"]).is_file()
            position = row["command"].index("--epsilon-vector")
            assert list(map(float, row["command"][position+1:position+3])) == row["epsilon"]
        with (output / "missing_column.csv").open() as stream:
            table = list(csv.DictReader(stream))
        assert len(table) == 2
        assert all(row["certificate_status"] == "ok" and row["comparison_basis"] == "different_executables" for row in table)
        timeout = next(row for row in table if float(row["epsilon_percent"]) == 1)
        assert timeout["historical_certificates_and_structured_seconds"].startswith("timeout")
        assert timeout["historical_structured_increment_speedup_percent"] == "n/a"
        # Seed averaging replaces dataset names by the family name. Sizes must
        # still form separate rows, and seeds must receive equal weight.
        extra_historical = [dict(row, dataset="torus_gauss_40_2", n_points=40, seed="2") for row in original]
        extra_observations = [dict(row, dataset="torus_gauss_40_2", n_points=40, seed="2") for row in rows]
        mixed = root / "mixed-sizes"
        mixed.mkdir()
        definitions["reports"]([*rows, *extra_observations], [*original, *extra_historical], mixed, planned)
        with (mixed / "missing_column.csv").open() as stream:
            sizes = list(csv.DictReader(stream))
        assert len(sizes) == 4 and {int(row["n_points"]) for row in sizes} == {20, 40}
        # Resume must regenerate missing reports without measuring anything again.
        (output / "missing_column.csv").unlink()
        with patch.dict(run.__globals__, execute=lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("repeated case"))):
            run(source, worker, output)
        assert (output / "observations.jsonl").read_bytes() == saved
        assert (output / "missing_column.csv").is_file()
        assert raw.read_bytes() == before
        # Failed measurements stay recorded as failures and are not retried on resume.
        failed = root / "failed"
        with patch.dict(run.__globals__, execute=lambda *args, **kwargs: dict(status="timeout", process_seconds=30)):
            run(source, worker, failed)
            run(source, worker, failed)
        failures = [json.loads(line) for line in (failed / "observations.jsonl").read_text().splitlines()]
        assert len(failures) == 2 and all("pruning_seconds" not in row for row in failures)
        # Preflight all inputs before writing results or starting a measurement.
        broken = [dict(row, input_sha256="changed") if row["epsilon_percent"] == 1 else row for row in original]
        raw.write_text("".join(json.dumps(row) + "\n" for row in broken))
        try:
            run(source, worker, root / "must-not-exist")
            raise AssertionError("Accepted a changed input")
        except ValueError as error:
            assert "Input missing or changed" in str(error)
        assert not (root / "must-not-exist").exists()
        raw.write_bytes(before)
        for destination in (source, source / "nested", root):
            try:
                run(source, worker, destination)
                raise AssertionError("Accepted output overlapping the source")
            except ValueError as error:
                assert "separate output directory" in str(error)
    print("PASS: exact historical cases/epsilons, certificate-only flags, seed tables, timeout handling, provenance, preflight and resume")


if __name__ == "__main__":
    main()
