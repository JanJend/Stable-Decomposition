"""Run with a Matplotlib Python: python -m experiments.support.check_generator_size_plot."""
import csv
import math
from pathlib import Path
import sys
import tempfile

from . import HERE


def main():
    sys.path.insert(0, str(HERE))
    import plot_generator_sizes as experiment

    with tempfile.TemporaryDirectory(prefix="generator-size-plot-") as name:
        csv_path = Path(name) / "results.csv"
        rows = []
        for family, _ in experiment.FAMILIES:
            for n in (20, 40):
                unfinished = family == "gauss_clust" and n == 40
                rows.append(dict(family=family, dataset=f"{family}_{n}", target_points=n,
                                 n_points=41 if family == "immuno" and n == 40 else n,
                                 epsilon_percent=0.5, input_generators=3, input_relations=7 if n == 20 else 22,
                                 i_peak_reduced_generators=n,
                                 k_peak_reduced_generators=0 if family == "immuno" and n == 20 else 5,
                                 i_final_generators="" if unfinished else 3, k_final_generators=1,
                                 status="timeout" if unfinished else "ok"))
        with csv_path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
        extra_path = Path(name) / "clusters_1280.csv"
        extra = dict(rows[0], family="gauss_clust", dataset="gauss_clust_1280", target_points=1280,
                     n_points=1280, input_generators=1280, input_relations=1629,
                     i_peak_reduced_generators=7208, k_peak_reduced_generators=5298)
        with extra_path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=extra)
            writer.writeheader()
            writer.writerow(extra)
        measured = experiment.read_percentages([csv_path, extra_path])
        assert len(measured) == 7
        original = [row for row in measured if row["n_points"] != 1280]
        assert [row["presentation_size"] for row in original] == [10, 25] * 3
        assert [row["i_percent"] for row in original] == [200, 160] * 3
        extended = next(row for row in measured if row["n_points"] == 1280)
        assert extended["presentation_size"] == 2909
        assert math.isclose(extended["i_percent"], 247.78274321072532)
        assert math.isclose(extended["k_percent"], 182.1244413887934)
        assert next(row for row in measured if row["family"] == "immuno")["k_percent"] == 0
        figure = experiment.plot(measured)
        figure.canvas.draw()
        assert all(axis.get_xscale() == axis.get_yscale() == "log" for axis in figure.axes)
        assert list(figure.axes[0].lines[0].get_ydata()) == [200, 160]
        assert list(figure.axes[1].lines[0].get_xdata()) == [10, 25, 2909]
        assert figure.axes[1].get_xlim()[1] > 2909
        assert [tick.get_text() for tick in figure.axes[1].get_xticklabels()] == ["10\n[20]", "25\n[40]", "2909\n[1280]"]
        assert [tick.get_text() for tick in figure.axes[2].get_xticklabels()] == ["10\n[20]", "25\n[41]"]
        assert figure.axes[1].collections[0].get_offsets()[0, 0] == 25  # Lower-bound marker uses module size.
        assert figure.axes[1].texts[0].xy[0] == 25  # Its arrow uses the same x coordinate.
        assert math.isnan(figure.axes[1].lines[0].get_ydata()[1])  # Lower bound is a separate arrow.
        assert math.isnan(figure.axes[2].lines[1].get_ydata()[0])  # No invented positive value for zero.
        notes = " ".join(text.get_text() for text in figure.texts)
        assert "Zero percentages" in notes and "lower bounds" in notes
        try:
            experiment.read_percentages([csv_path, csv_path])
        except ValueError as error:
            assert "duplicate" in str(error)
        else:
            raise AssertionError("Duplicate samples across CSVs must be rejected")
    print("PASS: combined results, module-size coordinates and labels, log-log axes and incomplete/zero handling")


if __name__ == "__main__":
    main()
