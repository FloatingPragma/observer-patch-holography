"""Plot receiver reach, crossing links, seal times, and repeated load readings."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


HERE = Path(__file__).resolve().parent
CLOSED = [1, 2, 3, 4, 8, 10, 13]


def draw(results, arrivals, output):
    runs = results["runs"]
    plt.rcParams.update({"figure.facecolor": "#071115", "axes.facecolor": "#071115",
                         "axes.labelcolor": "#d9f7f7", "text.color": "#d9f7f7",
                         "xtick.color": "#a8c5cb", "ytick.color": "#a8c5cb",
                         "axes.edgecolor": "#38555b", "legend.facecolor": "#071115",
                         "legend.edgecolor": "#38555b", "font.size": 10})
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 7.5), layout="constrained")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#29424a", linewidth=0.7)
        ax.set_axisbelow(True)
    reg, edge, seal, local = axes.flat

    for level in CLOSED:
        name = f"level{level}"
        sky = np.cumsum(arrivals[name])
        versions = np.arange(len(sky)) / runs[name]["seal_version"]
        color = "#4af1f2" if level >= 8 else "#d3a8fa"
        label = {1: "Levels 1–4", 8: "Levels 8, 10, 13"}.get(level)
        reg.plot(np.r_[versions, 1], np.r_[sky, sky[-1]] / sky[-1], color=color,
                 lw=1.25, alpha=0.62, label=label)
    reg.set_title("How much the centre has learned", loc="left", pad=7)
    reg.set(xlabel="Fraction of versions to the seal", ylabel="Share of final known origins",
            xlim=(0, 1), ylim=(0, 1.04))
    reg.yaxis.set_major_formatter(PercentFormatter(1))
    reg.legend(loc="upper left", fontsize=9)

    native_radius = np.arange(97)
    honeycomb_edges = 9 * (native_radius // 2) + np.where(native_radius % 2, 6, 3)
    edge.plot(native_radius, honeycomb_edges, color="#8da4aa", ls="--", label="All-open flat chart")
    for name, label, color in [("level4", "Level 4", "#d3a8fa"), ("level13", "Level 13", "#ffc488"),
                               ("level202-r7904", "Level 202 patch", "#4af1f2")]:
        values = np.array(runs[name]["bounded_boundary_and_material"])
        edge.plot(values[:, 0], values[:, 3], color=color, label=label)
    edge.set_title("Links between known and unknown stations", loc="left", pad=7)
    edge.set(xlabel="Radius in enrolled hops", ylabel="Enrolled crossing links", xlim=(0, 96))
    edge.legend(loc="upper left", fontsize=8, ncols=2)

    counts = [runs[f"level{k}"]["seal_version"] / (2**k) for k in CLOSED]
    seal.bar([str(k) for k in CLOSED], counts, color="#4af1f2", width=0.63)
    seal.axhline(6, ls="--", lw=1, color="#ffc488")
    seal.set_title("When the complete spheres finish", loc="left", pad=7)
    seal.set(xlabel="Sphere level", ylabel="Seal version divided by 2^level", ylim=(0, 6.75))

    for name, label, color in [
        ("level1", "Level 1", "#8da4aa"), ("level4", "Level 4", "#d3a8fa"),
        ("level13", "Level 13", "#ffc488"), ("level202-r7904", "Level 202 patch", "#4af1f2"),
    ]:
        record = runs[name]["matched_three_contact_panel"]
        fractions = np.array(record["before_each_contact_nonunit_counts"]) / record["same_three_contact_owners"]
        local.plot([1, 2, 3], fractions, "o-", color=color, label=label, ms=4)
    local.set_title("The same stations’ loads before each contact", loc="left", pad=7)
    local.set(xlabel="Mutual contact number", ylabel="Stations reading a vacancy or double",
              xticks=[1, 2, 3], ylim=(0.19, 0.37))
    local.yaxis.set_major_formatter(PercentFormatter(1))
    local.legend(loc="upper right", fontsize=8, ncols=2)
    fig.savefig(output, dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "sphere_scale.png")
    args = parser.parse_args()
    measured = json.loads((HERE / "sphere_scale.json").read_text())
    histories = json.loads((HERE / "arrivals.json").read_text())["runs"]
    draw(measured, histories, args.output)
