"""python -m experiments.support.check_random_generator_sizes (requires Matplotlib)."""
import math
from pathlib import Path
import sys

from . import HERE


def main():
    sys.path.insert(0, str(HERE))
    from plot_random_generator_sizes import plot
    from benchmark_generator_sizes import input_metadata, presentation_cases, preparation_summary, POINT_COUNTS, matched_density
    from benchmark_torus_runtime import parse_trace
    from benchmark_generator_sizes import parse_generators, size_summary
    from support.runtime import measure
    rows = [dict(parameters=dimension, presentation_size=size, i_percent="50", k_percent="25",
                 i_complete="True", k_complete="True", model="torus" if dimension == 2 else "graded-bernoulli")
            for dimension in (2, 3) for size in (40, 80, 160)]
    rows[1].update(i_complete="False")
    rows[3].update(k_percent="0")
    rows[-1].update(i_percent="", k_percent="", i_complete="False", k_complete="False", status="timeout")
    figure = plot(rows)
    figure.canvas.draw()
    assert all(axis.get_xscale() == axis.get_yscale() == "log" for axis in figure.axes)
    assert figure.axes[0].get_title() == "Gaussian torus, $H_1$\n2 parameters"
    assert figure.axes[1].get_title() == "Random modules\n3 parameters"
    assert list(figure.axes[0].lines[0].get_xdata()) == [40, 80, 160]
    assert figure.axes[0].lines[0].get_ydata()[1] == 50  # Connect observed timeout counts.
    assert figure.axes[0].lines[0].get_markevery() == [0, 2]  # Keep completion distinct.
    assert figure.axes[0].collections[0].get_offsets()[0, 0] == 80
    assert math.isnan(figure.axes[1].lines[1].get_ydata()[0])
    assert not figure.texts  # No bottom caption.
    import tempfile
    with tempfile.TemporaryDirectory() as name:
        path = Path(name) / "example.scc"
        path.write_text("scc2020\n3\n2 2 0\n1 1 1 ; 0\n0 0 0 ;\n0 0 0 ;\n1 1 1 ;\n")
        data = input_metadata(path, 3, 4)
        assert data["input_nonzeros"] == data["zero_relations"] == 1
        assert data["presentation_size"] == 4
        path.write_text("GENERATORS\tI\tinitial\t0\t0\t20\t0.1\n"
                        "GENERATORS\tI\traw\t1\t1\t30\t0.2\n"
                        "GENERATORS\tI\tcleaned\t1\t1\t25\t0.3\n"
                        "GENERATORS\tI\treduced\t1\t1\t21\t0.4\n"
                        "GENERATORS\tI\tfinal\t1\t0\t20\t0.5\n")
        counts = size_summary(parse_generators(path), dict(input_generators=20, presentation_size=40))
        assert counts["i_peak_generators"] == 30
        assert counts["i_peak_reduced_generators"] == 21
        path.write_text("STEP\tstart\tbasis\t0\t1\t0.1\t0\n"
                        "STEP\tstart\tend0\t0\t1\t0.2\t0\n"
                        "STEP\tend\tend0\t0\t1\t0.5\t0.3\n"
                        "STEP\tstart\thom_quotient\t0\t1\t0.5\t0\n")
        summary = preparation_summary(parse_trace(path)[1], 2)
        assert summary["end0_complete"] and summary["end0_seconds"] == 0.3
        assert not summary["hom_quotient_complete"] and summary["hom_quotient_seconds"] == 1.5
        assert summary["interrupted_stage"] == "hom_quotient"
        # A suspension-aware elapsed clock must expire even if Python uptime stalls.
        from unittest.mock import Mock, patch
        process = Mock()
        process.poll.return_value = -9
        process.wait.return_value = -9
        with patch("support.runtime.subprocess.Popen", return_value=process), \
             patch("support.runtime.time.clock_gettime", side_effect=[0, 61, 61]), \
             patch("support.runtime.time.monotonic", side_effect=AssertionError("Paused uptime clock used")):
            status, wall, _ = measure(["unused"], path, path.with_suffix(".err"), 60, timeout_clock="elapsed")
        assert status == "timeout" and wall == 61
        process.kill.assert_called_once()
    cases = presentation_cases(HERE / "data/manifest.csv", POINT_COUNTS[:6], None, "torus_gauss")
    assert [(c["input_generators"], c["input_relations"]) for c in cases] == [
        (14, 16), (71, 84), (175, 252), (479, 751), (1030, 1582), (2287, 3586)]
    assert [c["reference_points"] for c in cases] == POINT_COUNTS[:6]
    assert all(Path(c["reference_input"]).is_file() for c in cases)
    clusters = presentation_cases(HERE / "data/manifest.csv", POINT_COUNTS, None)
    assert [c["input_generators"] for c in clusters] == POINT_COUNTS
    assert [c["input_relations"] for c in clusters] == [28, 51, 113, 220, 452, 856, 1629]
    for case in clusters:
        assert case["reference_nonzeros"] == 2 * case["input_relations"]
        q = matched_density(case)
        assert math.isclose(q, 2 / case["input_generators"])
        assert math.isclose(q * case["input_generators"] * case["input_relations"], case["reference_nonzeros"])
        assert all(q * 2**d <= 1 for d in (2, 3))
    assert matched_density(clusters[0], 0.01) == 0.01
    balanced = presentation_cases(None, [], [40])[0]
    try:
        matched_density(balanced)
    except ValueError:
        pass
    else:
        raise AssertionError("Balanced sizes silently used a dense default")
    rows = [dict(row, model="gauss_clust") if row["parameters"] == 2 else row for row in rows]
    figure = plot(rows)
    assert figure.axes[0].get_title() == "Gaussian clusters, $H_0$\n2 parameters"
    same_dimension = [dict(row, parameters=2) for row in rows]
    figure = plot(same_dimension)
    figure.canvas.draw()
    assert len(figure.axes) == 2
    assert figure.axes[0].get_title() == "Gaussian clusters, $H_0$\n2 parameters"
    assert figure.axes[1].get_title() == "Random modules\n2 parameters"
    assert all(len(axis.lines[0].get_xdata()) == 3 for axis in figure.axes)
    figure = plot([row for row in same_dimension if row["model"] == "graded-bernoulli"])
    assert len(figure.axes) == 1
    figure = plot([dict(row, parameters=3, model="connected-graph") for row in rows if row["parameters"] == 3])
    assert figure.axes[0].get_title() == "Connected random graphs, $H_0$\n3 parameters"
    shared = [dict(row, reference_points=row["presentation_size"]) for row in rows if row["parameters"] == 2]
    shared += [dict(row, parameters=3, model="connected-graph") for row in shared]
    shared += [dict(row, model="torus_gauss") for row in shared[:3]]
    figure = plot(shared)
    figure.canvas.draw()
    assert [axis.get_title().split("\n")[0] for axis in figure.axes] == [
        "Gaussian clusters, $H_0$", "Connected random graphs, $H_0$", "Gaussian torus, $H_1$"]
    assert figure.axes[0].get_xticklabels()[0].get_text() == "40\n[40]"
    label = figure.axes[0].yaxis.label
    assert label.get_text() == r"$|b_0(-)/n|$"
    assert label.get_rotation() == 0 and label.get_position() == (0, 1.02)
    assert not figure.legends and not figure.texts
    assert [axis.get_legend() is not None for axis in figure.axes] == [False, True, False]
    assert [text.get_text() for text in figure.axes[1].get_legend().get_texts()] == ["$I$", "$K$"]
    multi = [dict(row, epsilon_percent=epsilon) for epsilon in (0.5, 1) for row in shared[:3]]
    figure = plot(multi)
    assert len(figure.axes) == 2 and all(len(axis.lines[0].get_xdata()) == 3 for axis in figure.axes)
    assert all("ε=" in axis.get_title() for axis in figure.axes)
    print("PASS: plots, SCC metadata, reference-matched sparse nnz and interrupted preparation timers")


if __name__ == "__main__":
    main()
