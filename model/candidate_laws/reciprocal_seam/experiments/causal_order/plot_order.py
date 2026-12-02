"""Plot the stored primary Hasse covers and the complete past of seam 10–13.

Run from RER with python -B -m model.candidate_laws.reciprocal_seam.experiments.causal_order.plot_order.
"""
import argparse
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
from scipy.sparse.csgraph import reverse_cuthill_mckee


HERE = Path(__file__).resolve().parent
INK = "#17344a"
EDGE = "#526779"
STYLES = {
    "Preparation": ("o", "#193c59"),
    "Quiet": ("o", "#258483"),
    "Strict": ("D", "#b44916"),
    "Abstained": ("s", "#727d8b"),
}
DECISIONS = {0: "Quiet", 1: "Strict", 3: "Abstained"}
TARGET = "s/10/13"


def graph(arm):
    g = nx.DiGraph()
    g.add_nodes_from(arm["events"])
    g.add_edges_from(arm["material_enrollment_covers"])
    if set(nx.transitive_reduction(g).edges) != set(g.edges):
        raise ValueError("The input contains edges outside the Hasse reduction")
    height, kind = {}, {}
    for e in nx.topological_sort(g):
        height[e] = max((height[p] + 1 for p in g.predecessors(e)), default=0)
        kind[e] = ("Preparation" if e.startswith("p/") else
                   DECISIONS[arm["events"][e]["writes"][f"receipt/{e}"]["decision"]])
    return g, height, kind


def full_layout(g, height):
    # The horizontal order reduces crossings on the owner adjacency graph.
    # All three vertical levels are the exact longest ancestry-chain lengths.
    owners = sorted(int(e[2:]) for e in g if e.startswith("p/"))
    neighbourhood = nx.Graph()
    neighbourhood.add_nodes_from(owners)
    for e in g:
        if e.startswith("s/"):
            _, a, b = e.split("/")
            neighbourhood.add_edge(int(a), int(b))
    adjacency = nx.to_scipy_sparse_array(neighbourhood, nodelist=owners, format="csr")
    permutation = reverse_cuthill_mckee(adjacency, symmetric_mode=True)
    x_owner = {owners[index]: i for i, index in enumerate(permutation)}
    centers = {e: np.mean([x_owner[int(n)] for n in e.split("/")[1:]]) for e in g}
    position = {}
    for rank in range(max(height.values())+1):
        events = sorted((e for e in g if height[e] == rank), key=lambda e: (centers[e], e))
        # Spread densely packed marks evenly. For the sparse upper layer,
        # retain parent proximity while keeping neighbouring marks distinct.
        linear = np.linspace(0, 1, len(events))
        for i, e in enumerate(events):
            x = linear[i] if rank <= 1 else 0.5*(linear[i] + centers[e]/(len(owners)-1))
            position[e] = (x, rank)
    return position


def draw(ax, g, pos, kind, full):
    light = "#687e8e"
    paths = [(pos[a], pos[b]) for a, b in sorted(g.edges)]
    ax.add_collection(LineCollection(paths, colors=light if full else EDGE,
                                     linewidths=0.44 if full else 1.5,
                                     alpha=0.37 if full else 0.85, zorder=1))
    for name, (shape, colour) in STYLES.items():
        coords = np.asarray([pos[e] for e in g if kind[e] == name])
        if len(coords):
            size = (np.where(coords[:, 1] == 2, 7.0, 5.7 if name == "Strict" else 2.2)
                    if full else 90)
            ax.scatter(coords[:, 0], coords[:, 1], s=size, marker=shape, c=colour,
                       edgecolors="none" if full else "white", linewidths=1.0, zorder=3)
    ax.set_xticks([])
    ax.tick_params(axis="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def local_past(ax, g, height, kind, title):
    subset = nx.ancestors(g, TARGET) | {TARGET}
    local = g.subgraph(subset)
    columns = {"p/10":0.16, "p/11":0.44, "p/13":0.82, "s/10/11":0.30, TARGET:0.61}
    if not subset <= columns.keys():
        raise ValueError("A new ancestor needs a label in the local panels")
    pos = {e:(columns[e],height[e]) for e in subset}
    draw(ax, local, pos, kind, full=False)
    for e in local:
        x, y = pos[e]
        if e.startswith("p/"):
            ax.annotate(f"Owner {e[2:]}", (x,y), xytext=(0,-12),
                        textcoords="offset points", ha="center", va="top", fontsize=10)
        else:
            label = "–".join(e.split("/")[1:]) + "  ·  " + kind[e].lower()
            ax.annotate(label, (x,y), xytext=(0,10), textcoords="offset points",
                        ha="center", va="bottom", fontsize=10, fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.94))
    ax.set_xlim(-0.02,1.02)
    ax.set_ylim(-0.45,2.43)
    ax.set_yticks([0,1,2], labels=["0","1","2"], fontsize=9, color=EDGE)
    ax.grid(axis="y", color="#e7edf0", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_title(title, loc="left", fontsize=11, pad=4, color=INK)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", type=Path, default=HERE/"primary_orders.json.gz")
    parser.add_argument("--destination", type=Path, default=HERE)
    args = parser.parse_args()
    arms = json.loads(gzip.decompress(args.graphs.read_bytes()))
    forward = graph(arms["source_2_0"])
    reverse = graph(arms["source_0_2"])
    g, height, kind = forward
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11, "text.color":INK,
                         "axes.labelcolor":INK, "svg.fonttype":"none"})
    fig = plt.figure(figsize=(13, 8), facecolor="white")
    fig.text(.083,.949,"The causal set of the primary observer records",
             fontsize=22, fontweight="bold", va="top")
    fig.text(.084,.887,"Reciprocal Seam v2   /   320-observer sphere", fontsize=12, color=EDGE)

    ax = fig.add_axes([.142,.483,.823,.277])
    fig.text(.083,.830,"Full Hasse diagram", fontsize=14, fontweight="bold")
    fig.text(.083,.791,f"Double at owner 8, vacancy at 20   ·   {len(g):,} events   ·   "
                       f"{g.number_of_edges():,} immediate dependencies", fontsize=11)
    draw(ax, g, full_layout(g,height), kind, full=True)
    for i in range(3):
        ax.text(-.023,i,f"{i}  ·  {sum(h == i for h in height.values())}",
                ha="right", va="center", fontsize=10, color=EDGE)
    ax.set_xlim(-.005,1.005)
    ax.set_ylim(-.09,2.10)
    ax.set_yticks([])
    fig.text(.047,.621,"Height · count", fontsize=10, color=EDGE, rotation=90, va="center")
    handles = [Line2D([0],[0], marker=shape, color=colour, linestyle="none", markersize=7,
                      label=name) for name,(shape,colour) in STYLES.items()]
    fig.legend(handles=handles,loc="upper right",bbox_to_anchor=(.977,.848),ncol=4,
               frameon=False,fontsize=10,handletextpad=.15,columnspacing=1.1)
    fig.text(.083,.447,"Edges read upward. Height counts dependencies. "
                       "Horizontal placement separates event labels.",fontsize=10,color=EDGE)

    fig.text(.083,.379,"The complete past of the 10–13 seam comparison",
             fontsize=14,fontweight="bold")
    fig.text(.083,.344,"One point per observed event. Both panels use the heights of the full order.",
             fontsize=10,color=EDGE)
    local_past(fig.add_axes([.103,.083,.38,.21]),*forward,"Double at 8, vacancy at 20")
    local_past(fig.add_axes([.59,.083,.38,.21]),*reverse,"Vacancy at 8, double at 20")
    fig.text(.083,.031,"Vertices are sealed owner preparations and mutually reported seam decisions. "
                       "The display encodes informational order.",fontsize=9,color=EDGE)
    args.destination.mkdir(parents=True, exist_ok=True)
    for suffix in ("png","svg"):
        fig.savefig(args.destination/f"primary_causal_set.{suffix}",dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
