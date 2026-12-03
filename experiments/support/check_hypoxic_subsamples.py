"""Check nested sampling and exact Hilbert-grid export on a known rectangle."""
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from . import ROOT


def main():
    from ..data.generate_hypoxic_subsamples import compare_grids, nested_indices
    selections = nested_indices(100, [20, 40], 42)
    assert set(selections[20]) < set(selections[40])
    assert all(len(indices) == n and len(set(indices)) == n for n, indices in selections.items())
    assert np.array_equal(selections[40], nested_indices(100, [20, 40], 42)[40])
    assert not np.array_equal(selections[40], nested_indices(100, [20, 40], 43)[40])
    sizes = [20, 41, 80, 160, 320, 640, 1281, 2552, 5120, 10240, 21124]
    region2 = nested_indices(21124, sizes, 42)
    assert np.array_equal(region2[21124], np.arange(21124))
    assert all(set(region2[a]) < set(region2[b]) for a, b in zip(sizes, sizes[1:]))
    try:
        nested_indices(10, [20], 42)
    except ValueError:
        pass
    else:
        raise AssertionError("An oversized sample was accepted")
    with tempfile.TemporaryDirectory(prefix="hypoxic-subsample-check-") as temporary:
        directory = Path(temporary)
        scc = directory / "rectangle.scc"
        # k[x,y]/(x^2,y), with its generator born at (0,-1).
        scc.write_text("scc2020\n2\n2 1 0\n2 -1 ; 0\n0 0 ; 0\n0 -1 ;\n")
        png, raw = directory / "rectangle.png", directory / "rectangle.json"
        renderer = str(ROOT / "build/experiment_hilbert")
        result = subprocess.run([renderer, str(scc), str(png), "Radius", "Codensity", "5", str(raw)],
                                capture_output=True, text=True, check=True)
        metrics = json.loads(result.stdout)
        grid = json.loads(raw.read_text())
        x, y, values = np.array(grid["x"]), np.array(grid["y"]), np.array(grid["values"])
        expected = (x[:, None] < 2) & (y[None, :] >= -1) & (y[None, :] < 0)
        assert values.shape == (1000, 700) and np.array_equal(values, expected)
        assert x[-1] == 5 and metrics["sampled_max_dimension"] == 1
        assert metrics["resolution_maps"] == 2 and metrics["far_corner_dimension"] == 0
        subprocess.run([renderer, str(scc), str(directory / "legacy.png")], check=True, capture_output=True)
        invalid = subprocess.run([renderer, str(scc), str(png), "Radius", "Codensity", "-1", str(raw)],
                                 capture_output=True, text=True)
        assert invalid.returncode != 0 and "positive" in invalid.stderr
        np.savez_compressed(directory / "grid.npz", x=x, y=y, values=values)
        records = [dict(n_points=n, full=i == 2, generators=1, relations=2, grids={"full": "grid.npz"})
                   for i, n in enumerate((5120, 10240, 15724))]
        compare_grids(records, directory, "full", 2)
        assert (directory / "hilbert_comparison_full.png").stat().st_size > 10000
    print("PASS: reproducible nested samples, exact Hilbert dimensions, legacy renderer, bounds and comparison plot")


if __name__ == "__main__":
    main()
