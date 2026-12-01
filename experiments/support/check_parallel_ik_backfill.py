"""Check the final-column policy, missing-seed handling, execution and resume."""
import json
from pathlib import Path
import statistics
import sys
import tempfile

from . import HERE


def main():
    sys.path.insert(0, str(HERE))
    import backfill_parallel_ik as replay
    config, historical = replay.prepare(replay.SOURCE, replay.HISTORICAL_WORKER)
    assert len(config["jobs"]) == 18
    samples = []
    for job in config["jobs"]:
        command = job["command"]
        assert all(flag in command for flag in ("--no-update-i-target", "--parallel-i", "--parallel-k"))
        assert not any(flag in command for flag in ("--update-i-target", "--no-parallel-i", "--no-parallel-k"))
        assert command[command.index("--threads") + 1] == "12"
        base = job["base"]
        reference = [r["pruning_seconds"] for r in historical
                     if (r["dataset"], r["epsilon_percent"]) == (base["dataset"], base["epsilon_percent"])]
        samples.append(dict(base, status="ok", repetition=1, pruning_seconds=statistics.median(reference) / 2,
                            process_seconds=1))
    with tempfile.TemporaryDirectory(prefix="parallel-ik-backfill-check-") as temporary:
        directory = Path(temporary)
        table = replay.reports(directory, samples, historical)
        assert len(table) == 6 and all(abs(r["speedup_factor"] - 2) < 1e-10 for r in table)
        table = replay.reports(directory, samples[:-1], historical)
        assert sum(r["status"] == "pending" for r in table) == 1
        failed = dict(samples[-1], status="timeout")
        failed.pop("pruning_seconds")
        table = replay.reports(directory, [*samples[:-1], failed], historical)
        assert sum(r["status"] == "timeout" and r["speedup_factor"] == "" for r in table) == 1
        job = config["jobs"][0]
        profile = ("Column storage: compact\nModule pruning options (0=off, 1=on): "
                   + " ".join(f"{k}={v}" for k, v in job["expected_module"].items())
                   + "\nComposition generator search: "
                   + " ".join(f"{k}={v}" for k, v in job["expected_search"].items()) + "\nTotal 1 0.04\n")
        wrong = directory / "wrong.log"
        wrong.write_text(profile.replace("parallel_k=1", "parallel_k=0"))
        try:
            replay.parse_profile(wrong, job, 1)
            raise AssertionError("Accepted disabled K grouping")
        except ValueError:
            pass
        worker = directory / "fake-worker"
        worker.write_text(f"#!{sys.executable}\nprint({profile!r})\n")
        worker.chmod(0o755)
        fake = dict(config, worker=str(worker), pruning_sha256=replay.digest(worker), jobs=[job])
        output = directory / "measurement"
        replay.run(output, fake, historical, None)
        saved = (output / "observations.jsonl").read_bytes()
        rows = replay.read_rows(output / "observations.jsonl")
        assert len(rows) == config["repeats"] and all(r["status"] == "ok" for r in rows)
        replay.run(output, fake, historical, None)
        assert (output / "observations.jsonl").read_bytes() == saved
        assert json.loads((output / "completed.json").read_text())["observations"] == len(rows)
    print("PASS: 18 exact inputs, Fast I off, I/K on, complete-seed factors, profile checks and resume")


if __name__ == "__main__":
    main()
