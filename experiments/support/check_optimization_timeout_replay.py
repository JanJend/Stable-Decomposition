"""Check reverse ordering, exact replay, profiles and one persistent deadline."""
import json
from pathlib import Path
import runpy
import sys
import tempfile

from . import HERE


def main():
    sys.path.insert(0, str(HERE))
    replay = runpy.run_path(str(HERE / "rerun_optimization_timeouts.py"), run_name="replay_check")
    config, original = replay["prepare"](replay["SOURCE"], replay["CERTIFICATES"], replay["HISTORICAL_WORKER"], 12)
    assert len(config["jobs"]) == 30
    assert [j["base"]["variant"] for j in config["jobs"][::3]] == [name for name, _ in reversed(replay["STEPS"])]
    assert {j["base"]["seed"] for j in config["jobs"]} == {"1", "2", "3"}
    assert all(j["base"]["epsilon_percent"] == 1 and j["base"]["n_points"] == 640 for j in config["jobs"])
    assert all(j["command"][j["command"].index("--threads") + 1] == "12" for j in config["jobs"])
    with tempfile.TemporaryDirectory(prefix="optimization-timeout-replay-check-") as temporary:
        directory = Path(temporary)
        worker = directory / "fake-worker"
        job = config["jobs"][0]
        worker.write_text(f"#!{sys.executable}\nimport time\nfrom pathlib import Path\n"
            + "counter = Path(__file__).with_suffix('.count')\n"
            + "time.sleep(2 if counter.exists() else 0.04)\ncounter.write_text('started')\n"
            + "print('Column storage: compact')\n"
            + "print('Module pruning options (0=off, 1=on): "
            + " ".join(f"{k}={v}" for k, v in job["expected_module"].items()) + "')\n"
            + "print('Composition generator search: "
            + " ".join(f"{k}={v}" for k, v in job["expected_search"].items()) + "')\n"
            + "print('Total 1 0.04')\n")
        worker.chmod(0o755)
        fake = dict(config, workers={"historical": str(worker)},
                    worker_hashes={"historical": replay["digest"](worker)}, jobs=[job])
        output = directory / "measurement"
        replay["run"](output, fake, original, 1.5)
        rows = replay["read_rows"](output / "observations.jsonl")
        assert any(row["status"] == "ok" and row["pruning_seconds"] == 0.04 for row in rows)
        assert rows[-1]["status"] == "total_timeout" and "pruning_seconds" not in rows[-1]
        assert all(row["timeout_seconds"] < 1.51 for row in rows)
        before = (output / "observations.jsonl").read_bytes()
        budget = (output / "budget.json").read_bytes()
        replay["run"](output, fake, original, 1.5)
        assert (output / "observations.jsonl").read_bytes() == before
        assert (output / "budget.json").read_bytes() == budget
        assert json.loads((output / "completed.json").read_text())["stop_reason"] == "shared_eight_hour_deadline"
        bad = directory / "bad-profile.log"
        bad.write_text("Total 1 1\nColumn storage: compact\n")
        try:
            replay["parse_profile"](bad, job, 2)
            raise AssertionError("Accepted a missing optimization profile")
        except ValueError:
            pass
    print("PASS: all 30 original cases in reverse order, exact commands/inputs, profile validation, shared deadline and resume")


if __name__ == "__main__":
    main()
