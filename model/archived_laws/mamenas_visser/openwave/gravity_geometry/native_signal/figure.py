"""Render the independent travel-time forecasts and held remote collar measurements."""

import json
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def render():
    r = json.loads((HERE / "results.json").read_text())
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "svg.fonttype": "none",
            "svg.hashsalt": "mamenas-visser-held-native-travel",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(11.5, 4.3), layout="constrained", width_ratios=(1.6, 1)
    )
    for j, (age, col) in enumerate(((0, "#27677d"), (9, "#a85123"), (32, "#697b42"))):
        rows = [r["readings"][f"{i}_{age}"] for i in range(8)]
        center = np.array([k["validation"]["ratio"] for k in rows])
        bounds = np.array([k["validation"]["mean_ratio_interval"] for k in rows])
        ax.errorbar(
            np.arange(8) + (j - 1) * 0.17,
            center,
            yerr=[center - bounds[:, 0], bounds[:, 1] - center],
            fmt="o",
            ms=4,
            color=col,
            capsize=2,
            label=f"Launch {age}",
        )
    ax.axvspan(2.5, 7.5, color="#cbdce0", alpha=0.2, zorder=-2)
    ax.axhline(1, color="#777", lw=1)
    ax.axhline(0.9, color="#aaa", ls="--", lw=0.8)
    ax.axhline(1.1, color="#aaa", ls="--", lw=0.8)
    ax.set(
        xticks=range(8),
        xticklabels=[f"{i + 1}" for i in range(8)],
        xlabel="12-link path (paths 4–8 held back)",
        ylabel="Observed / forecast mean arrival time",
        ylim=(0.88, 1.12),
        xlim=(-0.5, 7.5),
    )
    ax.set_title("Arrival times on the quiet material", loc="left", weight="bold")
    ax.legend(loc="upper left", ncol=3, fontsize=8, frameon=False)
    cap = r["spectrally_matched_source"]
    for x, (k, col) in enumerate(
        (("calibrated_cap_8", "#27677d"), ("calibrated_cap_9", "#a85123"))
    ):
        v = cap["arms"][k]["receiver"]
        mid = v["fraction"]
        lo, hi = v["interval"]
        bx.errorbar(
            [x],
            [mid],
            yerr=[[mid - lo], [hi - mid]],
            fmt="o",
            ms=8,
            capsize=5,
            color=col,
        )
    bx.set(
        xticks=[0, 1],
        xticklabels=["−1/24", "+1/24"],
        xlim=(-0.6, 1.6),
        ylim=(0.68, 0.86),
        xlabel="Source transfer at fixed energy marginals",
        ylabel="Fraction of distant receivers registering a hit",
    )
    bx.grid(axis="y", color="#ddd", lw=0.6)
    bx.set_title("Modular source on seam (0,5)", loc="left", weight="bold")
    fig.savefig(HERE / "native-travel.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    render()
