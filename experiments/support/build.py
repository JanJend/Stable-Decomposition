"""Build missing experiment tools in the project's normal CMake build."""
from pathlib import Path
import subprocess

from . import ROOT


def ensure_executable(path):
    path = Path(path).resolve()
    if path.is_file():
        return path
    build = ROOT / "build"
    targets = {build / name: name for name in (
        "lopper", "hom_reduction_benchmark", "end_quotient_benchmark",
        "pruning_random_runtime", "pruning_torus_runtime", "random_module", "experiment_hilbert")}
    targets[build / "aida/aida"] = "aida"
    if path not in targets:
        raise FileNotFoundError(f"Missing executable: {path}. Build the explicitly selected tool first.")
    if not (build / "CMakeCache.txt").is_file():
        subprocess.run(["cmake", "-S", str(ROOT), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release"], check=True)
    subprocess.run(["cmake", "--build", str(build), "--target", targets[path], "--parallel", "2"], check=True)
    if not path.is_file():
        raise FileNotFoundError(f"Build did not create {path}; use a Release build or supply the executable explicitly.")
    return path
