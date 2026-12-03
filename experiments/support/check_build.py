"""Check on-demand builds without modifying the developer's build directory."""
from pathlib import Path
import tempfile
from unittest.mock import patch

from . import build


def main():
    with tempfile.TemporaryDirectory() as name:
        root = Path(name).resolve()
        worker = root / "build/hom_reduction_benchmark"
        commands = []

        def run(command, **kwargs):
            commands.append(command)
            worker.parent.mkdir(parents=True, exist_ok=True)
            if "--build" in command:
                worker.touch()

        with patch.object(build, "ROOT", root), patch.object(build.subprocess, "run", run):
            assert build.ensure_executable(worker) == worker
            assert len(commands) == 2 and "-S" in commands[0] and "--target" in commands[1]
            build.ensure_executable(worker)
            assert len(commands) == 2  # Existing tools are not overwritten.
            worker.unlink()
            (worker.parent / "CMakeCache.txt").touch()
            build.ensure_executable(worker)
            assert len(commands) == 3 and "--build" in commands[-1]
            worker = root / "build/aida/aida"
            assert build.ensure_executable(worker) == worker
            assert commands[-1][commands[-1].index("--target") + 1] == "aida"
            try:
                build.ensure_executable(root / "custom/worker")
            except FileNotFoundError:
                pass
            else:
                raise AssertionError("An explicit missing worker must fail")
    print("On-demand build checks passed")


if __name__ == "__main__":
    main()
