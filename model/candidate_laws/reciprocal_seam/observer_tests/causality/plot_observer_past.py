"""Draw two views of the verified Level 202 read-from order."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
NAVY = "#213948"
TEAL = "#137368"
BLUE = "#44738f"
LIGHT = "#e5ebed"


def plot(receipt):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.9),
                                      gridspec_kw={"width_ratios": [1.27, 1]})
    fig.subplots_adjust(left=.08, right=.975, top=.77, bottom=.23, wspace=.34)
    fig.text(.055, .94, "Which events reach observer 0?", fontsize=20, weight="bold", color=NAVY)
    fig.text(.055, .869, "Reciprocal Seam v3   /   Level 202 slice   /   observer records",
             fontsize=10, color=BLUE)
    display = receipt["display"]
    home = receipt["center_offset"]
    nodes = display["nodes"]
    owners = {node["index"]: node["owner_offset"] for node in nodes}
    version = {node["index"]: node["version"] for node in nodes}
    # Layout follows the three observed supplier branches. The horizontal
    # placement has no metric interpretation.
    peer_nodes = sorted((i for i in owners if version[i] == 1 and owners[i] != home), key=owners.get)
    placement = {home: 0.0, **dict(zip((owners[i] for i in peer_nodes), [-3.8, -1.75, 2.0], strict=True))}
    for i in peer_nodes:
        children = sorted(b for a, b in display["covers"] if a == i and owners[b] not in placement)
        for delta, b in zip([-.59, .59][:len(children)], children, strict=True):
            placement[owners[b]] = placement[owners[i]] + delta
    for a, b in display["covers"]:
        home_edge = owners[a] == owners[b] == home
        left.plot([placement[owners[a]], placement[owners[b]]], [version[a], version[b]],
                  color=TEAL if home_edge else "#98a9b2", lw=2 if home_edge else 1.15, zorder=1)
    for i, owner in owners.items():
        left.scatter(placement[owner], version[i], s=85 if owner == home else 55,
                     c=TEAL if owner == home else NAVY, edgecolors="white", linewidths=1.0, zorder=2)
    left.set(xlim=(-4.88, 2.73), ylim=(-.3, 4.45), xticks=[], yticks=range(5),
             ylabel="Local journal version")
    left.set_title("From preparation to version 4", loc="left", fontsize=13, color=NAVY, weight="bold")
    left.legend(handles=[Line2D([], [], marker="o", linestyle="", color=TEAL, label="Observer 0"),
                         Line2D([], [], marker="o", linestyle="", color=NAVY, label="Other observers")],
                loc="upper left", bbox_to_anchor=(-.04, -.07), frameon=False, ncol=2, fontsize=9)
    full = receipt["by_tip"][-1]
    past = full["tip_past_including_tip"]["events_per_version"]
    both = full["closed_interval_from_home_preparation"]["events_per_version"]
    versions = range(len(past))
    right.bar(versions, past, color="#adc4d2", width=.76, label="Entire past of the tip")
    right.bar(versions, both, color=TEAL, width=.76, label="Also descended from observer 0’s preparation")
    right.set(xlabel="Local journal version", ylabel="Events", xticks=[0, 4, 8, 12, 16], xlim=(-.8, 16.8))
    right.set_title("The past of version 16", loc="left", fontsize=13, color=NAVY, weight="bold")
    right.legend(loc="upper right", fontsize=8, frameon=False, handlelength=1.1)
    for axis in (left, right):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color=LIGHT)
        axis.spines[["left", "right", "top"]].set_visible(False)
        axis.spines["bottom"].set_color(LIGHT)
        axis.tick_params(axis="both", length=0, colors=NAVY)
        axis.yaxis.label.set_color(NAVY)
        axis.xaxis.label.set_color(NAVY)
    fig.text(.055, .055, "Read upward. Lines show direct dependencies. Horizontal placement in the diagram is for legibility.",
             color=NAVY, fontsize=9)
    fig.savefig(HERE / "observer-past.png", dpi=190, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plot(json.loads((HERE / "observer-past.json").read_text()))
