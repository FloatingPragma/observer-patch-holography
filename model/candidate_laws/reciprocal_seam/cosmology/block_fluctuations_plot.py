"""Plot finite load readbacks; no physical wavenumber or CMB scale is assigned."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent


def draw(payload, output):
    runs = {row["run"]: row["paired_statistics"] for row in payload["runs"]}
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.25), layout="constrained")
    fig.patch.set_facecolor("white")
    labels = {"level4": ("L4 whole sphere", "#8161a8"),
              "level8": ("L8", "#358589"),
              "level10": ("L10", "#855039"),
              "level13": ("L13", "#153b64"),
              "level202-r7904": ("L202 open slice", "#bb4a24")}
    ref = runs["level202-r7904"]
    a.plot([row["stations_per_subtriangle"] for row in ref],
           [row["independent_preparation_RMS_reference"] for row in ref],
           "--", color="#626674", alpha=.9, label="Independent-label reference")
    for name, (label, color) in labels.items():
        values = runs[name]
        x = [row["stations_per_subtriangle"] for row in values]
        a.plot(x, [row["initial_RMS_about_load_one"] for row in values],
               color=color, marker=".", alpha=.85, label=label)
        b.plot(x, [row["settled_to_initial_RMS_ratio"] for row in values],
               color=color, marker=".", label=label)
    for panel, title in [(a, "Initial patch averages"), (b, "What settling changes")]:
        panel.set_xscale("log", base=4)
        panel.set_xticks([1, 16, 256, 4096, 16384], ["1", "16", "256", "4,096", "16,384"])
        panel.set_xlabel("Stations in each native subtriangle")
        panel.set_title(title, loc="left", weight="bold")
        panel.grid(axis="y", alpha=.23)
        panel.spines[["top", "right"]].set_visible(False)
    a.set_yscale("log")
    a.set_ylabel("RMS mean deviation from load one")
    a.legend(frameon=False, fontsize=8)
    b.axhline(1, linestyle="--", color="#626674", linewidth=1)
    b.set_ylabel("Settled RMS as share of initial RMS")
    b.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    fig.savefig(output, dpi=135)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=HERE / "block-fluctuations.json")
    p.add_argument("--output", type=Path, default=HERE / "block-fluctuations.png")
    args = p.parse_args()
    draw(json.loads(args.input.read_text()), args.output)
