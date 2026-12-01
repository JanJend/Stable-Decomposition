#!/usr/bin/env python3
"""Plot observed I/K growth against n for geometric and random modules."""
import argparse
import csv
import math
from pathlib import Path

from support import HERE
from support.inputs import FAMILIES


def plot(rows):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter, ScalarFormatter

    model_order = {"gauss_clust": 0, "connected-graph": 1, "torus": 2, "torus_gauss": 2}
    groups = sorted({(int(row["parameters"]), row.get("model", ""), row.get("epsilon_percent", "")) for row in rows},
                    key=lambda group: (model_order.get(group[1], 3), group))
    figure, axes = plt.subplots(1, len(groups), figsize=(5.5 * len(groups), 4.7), sharey=True, squeeze=False)
    axes = axes[0]
    positive = [float(row[f"{obj}_percent"]) for row in rows for obj in ("i", "k")
                if row[f"{obj}_percent"] and float(row[f"{obj}_percent"]) > 0]
    if not positive:
        raise ValueError("No positive measured counts for a logarithmic y-axis")
    multiple_epsilons = len({row.get("epsilon_percent", "") for row in rows}) > 1
    for axis, (dimension, model, epsilon) in zip(axes, groups):
        samples = sorted((row for row in rows if int(row["parameters"]) == dimension and row.get("model", "") == model and row.get("epsilon_percent", "") == epsilon),
                         key=lambda row: int(row["presentation_size"]))
        x = [int(row["presentation_size"]) for row in samples]
        if not x:
            raise ValueError(f"No measurements for {dimension} parameters")
        axis.set_xscale("log", base=2)
        axis.set_yscale("log")
        for obj, label, color, marker, style in (("i", "$I$", "#2463A6", "o", "-"),
                                                 ("k", "$K$", "#C85835", "s", "--")):
            y = [float(row[f"{obj}_percent"]) if row[f"{obj}_percent"]
                 and float(row[f"{obj}_percent"]) > 0
                 else math.nan for row in samples]
            complete = [index for index, row in enumerate(samples) if row[f"{obj}_complete"] == "True"]
            axis.plot(x, y, style, color=color, marker=marker, markevery=complete,
                      linewidth=1.7, markersize=5, label=label)
            for row in samples:
                value = row[f"{obj}_percent"]
                if value and float(value) > 0 and row[f"{obj}_complete"] != "True":
                    value, size = float(value), int(row["presentation_size"])
                    axis.scatter(size, value, marker="^", facecolors="white", edgecolors=color, zorder=4)
                    axis.annotate("", xy=(size, value * 1.15), xytext=(size, value),
                                  arrowprops=dict(arrowstyle="->", color=color, linewidth=1.2))
        missing_rows = [row for row in samples if not row["i_percent"] and not row["k_percent"]]
        missing = [int(row["presentation_size"]) for row in missing_rows]
        if missing:
            axis.scatter(missing, [0.03] * len(missing), transform=axis.get_xaxis_transform(),
                         marker="x", color="0.4", zorder=4)
            if len(missing) == len(samples):
                axis.text(0.5, 0.6, "No I/K measurements", transform=axis.transAxes,
                          ha="center", color="0.4")
        axis.axhline(100, color="0.65", linewidth=0.8, linestyle=":", zorder=0)
        models = {row.get("model") for row in samples}
        kind = ("Gaussian clusters, $H_0$" if models == {"gauss_clust"} else
                "Connected random graphs, $H_0$" if models == {"connected-graph"} else
                "Gaussian torus, $H_1$" if models <= {"torus", "torus_gauss"} else
                f"{FAMILIES[model][0]}, $H_{FAMILIES[model][1]}$" if model in FAMILIES else "Random modules")
        axis.set(title=f"{kind}\n{dimension} parameters" + (f" · ε={epsilon}%" if multiple_epsilons else ""), xlabel="$n$", xlim=(min(x) / 1.25, max(x) * 1.25),
                 ylim=(min(positive) / 1.4, max(105, max(positive) * 1.4)))
        axis.set_xticks(x)
        if all(row.get("reference_points") for row in samples):
            axis.set_xticklabels([f"{row['presentation_size']}\n[{row['reference_points']}]" for row in samples])
            axis.set_xlabel("$n$ [number of points]")
        else:
            axis.xaxis.set_major_formatter(ScalarFormatter())
        axis.tick_params(axis="x", labelsize=9)
        axis.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}%"))
        axis.yaxis.set_minor_formatter(NullFormatter())
        axis.grid(True, which="major", color="0.9", linewidth=0.6)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(r"$|b_0(-)/n|$", rotation=0, ha="left", va="bottom")
    axes[0].yaxis.set_label_coords(0, 1.02)
    axes[len(axes) // 2].legend(loc="upper left", ncol=2, frameon=False)
    figure.tight_layout()
    return figure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE / "results/generator_sizes/results.csv")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--output-name", default="random_generator_sizes_loglog")
    args = parser.parse_args()
    with args.input.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    figure = plot(rows)
    directory = args.output_dir or args.input.parent
    directory.mkdir(parents=True, exist_ok=True)
    import matplotlib as mpl
    with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
        for suffix in ("png", "svg", "pdf"):
            figure.savefig(directory / f"{args.output_name}.{suffix}", dpi=300, facecolor="white")
    print(f"Saved random-generator figure in {directory}")


if __name__ == "__main__":
    main()
