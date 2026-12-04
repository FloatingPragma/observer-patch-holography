"""Plot comparable fractions in open journal intervals against flat reference fractions."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def render(receipt, destination):
    result = json.loads(receipt.read_text())
    fig, ax = plt.subplots(figsize=(7.2, 3.9), layout="constrained")
    fig.patch.set_facecolor("#071115")
    ax.set_facecolor("#071115")
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#65848a")
    ax.tick_params(colors="#a9c4c8")
    ax.xaxis.label.set_color("#cae9e9")
    ax.yaxis.label.set_color("#cae9e9")
    ax.set(xlabel="Interval span in journal versions", ylabel="Comparable fraction of interior events",
           xscale="log", xlim=(3.5, 150), ylim=(0.07, 0.42))
    ticks = [4, 8, 16, 32, 64, 128]
    ax.set_xticks(ticks, ticks)
    ax.minorticks_off()
    ax.grid(axis="y", color="#29424a", linewidth=0.6)
    for name, lbl, color, symbol in [
        ("productive_intervals", "Recorded suppliers", "#4af1f2", "o"),
        ("central_full_consultation_intervals", "All enrolled consultations", "#ffb562", "s"),
    ]:
        observations = result[name]
        ax.plot([p["span_versions"] for p in observations],
                [p["open_diamond"]["ordering_fraction"] for p in observations],
                color=color, marker=symbol, label=lbl)
    for dimension, fraction in (("2+1", 8/35), ("3+1", 1/10)):
        ax.axhline(fraction, color="#b0c8c8", linewidth=0.8, linestyle="--")
        ax.text(4, fraction + 0.009, f"Flat {dimension}D reference", color="#b0c8c8", fontsize=9)
    ax.legend(loc="upper right", facecolor="#071115", edgecolor="#29424a", labelcolor="#cae9e9")
    fig.savefig(destination, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    render(args.receipt, args.destination)
