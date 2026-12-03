"""Plot first arrivals in the selected observers' complete histories and slice prefix."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
import numpy as np


HERE = Path(__file__).resolve().parent


def main():
    fig, axes = plt.subplots(3, 1, figsize=(8.6, 8.5), layout="constrained")
    fig.suptitle("New readings in a single observer’s electric-release journal", weight="bold")
    for ax, name, label in zip(axes, ["level8-observer0", "level10-observer0", "level202-central"],
                                ["Level 8 · observer 0", "Level 10 · observer 0",
                                 "Level 202 slice · central observer"], strict=True):
        receipt = json.loads((HERE/f"{name}.json").read_text())
        with np.load(HERE/receipt["journal"]) as archive:
            versions = np.cumsum(archive["version_delta"], dtype="<i4")
        counts = np.bincount(versions)[1:]
        ax.plot(np.arange(1, len(counts)+1), counts, color="#176960", lw=.85)
        ax.set_xlim(0, len(counts)*1.02)
        ax.set_ylim(0, counts.max()*1.23)
        ax.set_title(label, loc="left", weight="bold", size=11)
        depth = receipt["last_exact_version"]
        end = f"Sealed at version {depth+1:,}" if receipt["closure_certified"] else f"Certified through version {depth:,}"
        ax.text(.035, .9, f"{receipt['origin_count']:,} origins · {end}", transform=ax.transAxes, size=9)
        ax.set_ylabel("New origin readings")
        ax.yaxis.set_major_locator(MaxNLocator(4, integer=True))
        ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.grid(axis="y", alpha=.23)
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlabel("Productive local version")
    fig.savefig(HERE/"selected-histories.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
