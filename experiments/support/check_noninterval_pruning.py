"""Check false AIDA flags, common epsilon, saved outputs and stop-on-failure."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest.mock import patch

from . import HERE, ROOT

# Block 2 has dim=2 at (2,1), despite the native interval label. Block 3 is
# an interval. The distant free block tests scaling by the entire input.
FIXTURE = (
    "scc2020sum\n4\n\ncyclic\nscc2020\n2\n1 1 0\n1 0 ; 0\n0 0 ;\n"
    "\ninterval\nscc2020\n2\n4 3 0\n1 2 ; 0 1\n2 2 ; 0 2\n3 1 ; 1 2\n4 0 ; 2\n0 2 ;\n1 1 ;\n2 0 ;\n"
    "\ninterval\nscc2020\n2\n2 3 0\n1 2 ; 0 1\n2 1 ; 1 2\n0 2 ;\n1 1 ;\n2 0 ;\n"
    "\nfree\nscc2020\n2\n0 1 0\n1000 100 ;\n"
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lopper", type=Path, default=ROOT / "build/lopper")
    parser.add_argument("--aida", type=Path, default=ROOT / "build/aida/aida")
    args = parser.parse_args()
    worker = args.lopper.resolve()
    sys.path.insert(0, str(HERE))
    import prune_noninterval_summands as experiment

    (HERE / "results").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=HERE / "results", prefix="check-summand-pruning-") as name:
        temporary = Path(name)
        source = temporary / "input.sccsum"
        source.write_text(FIXTURE)
        info = experiment.inspect_decomposition(source)
        assert info["checked_types"] == dict(cyclic=1, **{"non-interval": 1}, interval=1, free=1)
        assert info["classification_corrections"] == [dict(summand_index=2, reported="interval", certified="non-interval")]
        for invalid in ("scc2020\n2\n0 1 0\n0 0 ;\n", FIXTURE[:-15], FIXTURE + "trailing\n",
                        FIXTURE.replace("1 0 ; 0", "0 0 ; 0")):
            source.write_text(invalid)
            try:
                experiment.inspect_decomposition(source)
            except ValueError:
                pass
            else:
                raise AssertionError("Malformed, ordinary, or nonminimal input accepted")
        source.write_text(FIXTURE)
        original_hash = experiment.digest(source)
        common = [str(source), "--lopper", str(worker), "--aida", str(args.aida.resolve()), "--threads", "2", "--timeout", "30"]
        for label, scale in (("identity", ["--epsilon", "0"]), ("erased", ["--epsilon-percent", "1"])):
            output = temporary / label
            experiment.main([*common, *scale, "--output-dir", str(output)])
            summary = json.loads((output / "summary.json").read_text())
            settings = json.loads((output / "settings.json").read_text())
            with (output / "index.csv").open() as stream:
                row, = csv.DictReader(stream)
            assert summary["status"] == "complete" and summary["completed"] == 1
            assert summary["aida_started_utc"] >= summary["pruning_finished_utc"]
            assert summary["aida_phase_wall_seconds"] >= summary["aida_process_wall_seconds"]
            assert summary["pruning_phase_wall_seconds"] >= summary["pruning_process_wall_seconds"]
            assert row["summand_index"] == "2" and row["aida_type"] == "interval" and row["checked_type"] == "non-interval"
            assert experiment.digest(output / row["file"]) == row["sha256"] and float(row["wall_seconds"]) > 0
            with (output / row["file"]).open() as stream:
                pruned = experiment.read_presentation(stream, minimal=True)
            if label == "identity":
                assert len(pruned.births) == 3 and len(pruned.columns) == 4
                assert (output / "modules.txt").read_text().splitlines() == [row["file"]]
                assert summary["aida_completed"] == summary["indecomposables"] == 1
                assert summary["aida_process_wall_seconds"] > 0
                component, = experiment.summands(output / "all_indecomposables.sccsum")
                assert component[2].kind() == "non-interval"
            else:
                assert settings["epsilon_vector"] == [10, 1]  # Not [0.04, 0.02] from block 2.
                assert not pruned.births and summary["zero"] == 1 and not (output / "modules.txt").read_text()
                assert summary["aida_completed"] == summary["indecomposables"] == 0
                assert not list(experiment.summands(output / "all_indecomposables.sccsum"))

        # A memory failure in the first of TWO non-intervals must never start the next.
        noninterval = list(experiment.summands(source))[1][2].text
        source.write_text("scc2020sum\n2\n\nnon-interval\n" + noninterval + "\nnon-interval\n" + noninterval)
        # Two copies prove the phase barrier and retained multiplicities.
        ordered = temporary / "ordered"
        with patch.object(experiment, "measure", wraps=experiment.measure) as measure:
            experiment.main([*common, "--epsilon", "0", "--output-dir", str(ordered)])
            assert [Path(call.args[0][0]).name for call in measure.call_args_list] == [worker.name, worker.name, args.aida.name, args.aida.name]
            assert all(call.args[0][call.args[0].index("--threads") + 1] == "2" for call in measure.call_args_list[:2])
        collected = list(experiment.summands(ordered / "all_indecomposables.sccsum"))
        assert len(collected) == 2 and collected[0][2].text == collected[1][2].text
        with (ordered / "indecomposables.csv").open() as stream:
            components = list(csv.DictReader(stream))
        assert [row["source_summand"] for row in components] == ["1", "2"]
        assert all(experiment.digest(ordered / row["file"]) == row["sha256"] for row in components)
        failed = temporary / "failed"
        with patch.object(experiment, "measure", return_value=("memory_limit", 0.01, "Worker exited with status 75")) as measure:
            try:
                experiment.main([*common, "--epsilon-vector", "0.01", "0.02", "--output-dir", str(failed)])
            except RuntimeError:
                pass
            else:
                raise AssertionError("A failed pruning process must fail the experiment")
            assert measure.call_count == 1
        assert json.loads((failed / "summary.json").read_text())["status"] == "failed"
        assert not (failed / "modules.txt").read_text()
        assert not (failed / "all_indecomposables.sccsum").exists()
        # AIDA failure also stops, without publishing an incomplete collection.
        actual_measure = experiment.measure
        def fail_aida(command, *arguments):
            if Path(command[0]) == args.aida.resolve():
                return "error", 0.01, "AIDA failed"
            return actual_measure(command, *arguments)
        failed_aida = temporary / "failed-aida"
        with patch.object(experiment, "measure", side_effect=fail_aida) as measure:
            try:
                experiment.main([*common, "--epsilon", "0", "--output-dir", str(failed_aida)])
            except RuntimeError:
                pass
            else:
                raise AssertionError("AIDA failure must stop the experiment")
            assert measure.call_count == 3  # Both prunings, only the first AIDA attempt.
        assert json.loads((failed_aida / "summary.json").read_text())["phase"] == "aida"
        assert not (failed_aida / "all_indecomposables.sccsum").exists()
        source.write_text(FIXTURE)
        assert experiment.digest(source) == original_hash
        crops = temporary / "crops"
        crops.mkdir()
        # Create in reverse order; selection must still complete 20, then 40.
        for n in (40, 20):
            (crops / f"HarvardCRC1_097_CD45_crop_{n}_H1.sccsum").write_text(FIXTURE)
        batch = temporary / "batch"
        experiment.main([*common[1:], "--colorectal-max-points", "40", "--decomposition-dir", str(crops),
                         "--epsilon", "0", "--output-dir", str(batch)])
        with (batch / "results.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert [row["n_points"] for row in rows] == ["20", "40"]
        assert all(row["status"] == "complete" and row["indecomposables"] == "1" for row in rows)
        assert json.loads((batch / "batch_summary.json").read_text())["status"] == "complete"
    print("PASS: corrected flags, common epsilon, zero outputs, strict phase barrier, AIDA, multiplicities, hashes and stop-on-failure in both phases")


if __name__ == "__main__":
    main()
