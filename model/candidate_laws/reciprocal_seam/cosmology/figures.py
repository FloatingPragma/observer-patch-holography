"""Render the selected receivers' journal growth and measured electric time series."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from field import measure


def axes():
    fig, ax = plt.subplots(figsize=(7.2, 3.8), layout="constrained")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#29424a", linewidth=0.6)
    ax.tick_params(labelsize=10)
    return fig, ax


def render(archive, output):
    plt.rcParams.update({"figure.facecolor": "#071115", "axes.facecolor": "#071115",
                         "axes.edgecolor": "#65848a", "axes.labelcolor": "#cae9e9",
                         "text.color": "#cae9e9", "xtick.color": "#a9c4c8", "ytick.color": "#a9c4c8",
                         "legend.frameon": False, "font.size": 11})
    runs = json.loads(Path(__file__).with_name("arrivals.json").read_text())["runs"]
    fig, ax = axes()
    for run, label, colour, style in [
        ("level202-r7904", "Level 202 · open prefix", "#4af1f2", "-"),
        ("level8", "Level 8 · sealed", "#eee8d0", ":"),
        ("level10", "Level 10 · sealed", "#e3998a", "--"),
        ("level13", "Level 13 · sealed", "#ffb562", "-.")
    ]:
        series = runs[run] if run.startswith("level202-") else [*runs[run], 0]
        ax.plot(np.linspace(0, 1, len(series)), 100 * np.cumsum(series) / sum(series),
                color=colour, linestyle=style, linewidth=2, label=label)
    ax.set(xlabel="Fraction of versions to cutoff or seal", ylabel="Share of recorded origins (%)",
           xlim=(0, 1), ylim=(0, 102))
    ax.legend(loc="upper left", fontsize=9.5)
    fig.savefig(output / "journal-growth.png", dpi=155)
    plt.close(fig)

    _, observed = measure(archive)
    fig, ax = axes()
    window = np.arange(2900, 3001)
    for i, colour in enumerate(["#4af1f2", "#ffb562"]):
        ax.plot(window, observed[window, i], color=colour, linewidth=1.5, label=f"Receiver {i + 1}")
    ax.axhline(0, color="#a9c4c8", linewidth=0.6)
    ax.set(xlabel="Field tick", ylabel="Outward electric flux (units of e/3)", xlim=(2900, 3000))
    ax.legend(ncol=2, loc="upper right", fontsize=9)
    ax.margins(y=0.25)
    fig.savefig(output / "receiver-flux.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(args.archive, args.output)
