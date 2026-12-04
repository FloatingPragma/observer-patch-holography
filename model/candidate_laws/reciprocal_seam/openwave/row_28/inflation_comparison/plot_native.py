#!/usr/bin/env python3
"""Render the paired archived load readings from results.json."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def render(source, output):
    runs = {row["run"]: row["paired_statistics"]
            for row in json.loads(source.read_text())["block_fluctuations"]["runs"]}
    sizes = [row["stations_per_subtriangle"] for row in runs["level202-r7904"]]
    series = {k: [100 * row["settled_to_initial_RMS_ratio"] for row in v]
              for k, v in runs.items()}
    low = [min(vals) for vals in zip(*(series[k] for k in ("level8", "level10", "level13")))]
    high = [max(vals) for vals in zip(*(series[k] for k in ("level8", "level10", "level13")))]
    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "path",
                                "svg.hashsalt": "oph-inflation-native-contrast"})
    bg, ink, note, blue, grid = "#fcfcfa", "#172538", "#34455b", "#12536b", "#d9e1e6"
    fig = plt.figure(figsize=(7.4, 5.30), facecolor=bg)
    ax = fig.add_axes([.115, .265, .82, .45], facecolor=bg)
    ax.set(xscale="log", xlim=(.75, 23000), ylim=(80.8, 103.7))
    ax.set_xticks(sizes[::2] + [sizes[-1]], ["1", "16", "256", "4,096", "16,384"])
    ax.set_yticks([84, 88, 92, 96, 100], ["84%", "88%", "92%", "96%", "100%"])
    ax.tick_params(labelsize=13, labelcolor=ink, color=ink)
    ax.minorticks_off()
    ax.grid(axis="y", color=grid)
    ax.spines[["right", "top"]].set_visible(False)
    ax.axhline(100, color=note, linestyle=(0, (4, 3)), lw=1.3)
    ax.fill_between(sizes, low, high, color="#d5dfd7", zorder=2)
    for k in ("level8", "level10", "level13"):
        ax.plot(sizes, series[k], lw=1.0, color="#667869", zorder=3)
    ax.plot(sizes, series["level202-r7904"], "o-", color=blue, lw=2.65, markersize=5.3, zorder=4)
    fig.text(.07, .907, "How much did repair smooth?", color=ink, fontsize=27, fontweight="bold")
    fig.text(.07, .833, "Remaining load variation, as % of the start", color=note, fontsize=17)
    fig.text(.07, .76, "● Level 202 slice", color=blue, fontweight="bold", fontsize=14)
    fig.text(.405, .76, "Lines: complete Levels 8, 10 and 13", color="#4f6351", fontsize=14)
    fig.text(.51, .153, "Stations averaged in each native triangle", color=ink, fontsize=15, ha="center")
    fig.text(.07, .088, "100% means no change in root-mean-square load variation.", color=note, fontsize=12.5)
    fig.text(.07, .039, "These station counts are not physical wavelengths.", color=note, fontsize=12.5)
    fig.savefig(output, format="svg", metadata={
        "Title": "Primary repair reduces local load variation",
        "Description": (
            "Each curve compares the same station panels before and after primary repair. "
            "All four curves start near 84 percent at one station and end near 100 percent "
            "at 16384 stations per panel. Native load is not physical density."
        ),
        "Date": "2026-12-04",
    })
    plt.close(fig)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("source", type=Path)
    arg.add_argument("output", type=Path)
    args = arg.parse_args()
    render(args.source, args.output)
