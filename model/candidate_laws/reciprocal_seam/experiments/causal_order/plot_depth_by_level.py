"""Plot the finite depth measurements. Run from any directory after depth_sweep."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent


def main():
    levels = json.loads((HERE / "depth_sweep_results.json").read_text())["levels"]
    slice_order = json.loads((HERE / "level202_primary_results.json").read_text())
    slice_succession = json.loads((HERE / "level202_succession_results.json").read_text())
    fig, ax = plt.subplots(figsize=(9, 4.9))
    fig.subplots_adjust(top=.77, left=.09, right=.95, bottom=.20)
    fig.suptitle("How deep are Reciprocal Seam’s shared records?", x=.09, y=.97,
                 ha="left", weight="bold", fontsize=17)
    series = [
        ("primary_read_from_height_edges", "Material ancestry (links)", "#156054", "D", -.1,
         slice_order["full_buffered_primary_order"]["maximum_material_enrollment_height"]),
        ("endpoint_succession_max_seam_events", "Successive comparisons (events)", "#a54c14", "o", .1,
         slice_succession["buffered"]["maximum_seam_events"]),
    ]
    legend = []
    for field, label, color, marker, offset, observed_slice in series:
        for entry in levels:
            x = entry["level"] + offset
            low, high = entry["range_across_preparations"][field]
            ax.plot([x, x], [low, high], lw=2, color=color)
            ax.scatter([x, x], [low, high], s=27, marker=marker, color=color, zorder=3)
        ax.scatter([10 + offset], [observed_slice], s=48, marker=marker, color=color, zorder=3)
        legend.append(Line2D([], [], color=color, marker=marker, lw=1.5, label=label))
    ax.axhline(2, color="#156054", lw=.8, ls="--", alpha=.65)
    ax.axvline(9.05, color="#889096", lw=.8)
    ax.legend(handles=legend, bbox_to_anchor=(0, 1.024), loc="lower left", ncol=2,
              frameon=False, borderaxespad=0)
    ax.set_xticks([v["level"] for v in levels] + [10],
                  [str(v["level"]) for v in levels] + ["Level 202\nbuffered slice"])
    ax.set_yticks(range(0, 21, 4))
    ax.set_ylim(0, 20.3)
    ax.set_xlim(.5, 10.8)
    ax.set_ylabel("Longest measured chain")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e4e8e8", lw=.8)
    ax.spines[["right", "top"]].set_visible(False)
    fig.text(.09, .037, "Levels 1–8 are complete spheres. Bars span four preparations at each level. "
             "The Level 202 slice is one preparation.", fontsize=9)
    fig.savefig(HERE / "depth_by_level.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
