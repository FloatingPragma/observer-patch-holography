"""Display a certified flat embedding and the fitted future cone from owner 10.

Run from RER with python -B -m model.candidate_laws.reciprocal_seam.experiments.causal_order.plot_embedding.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from .flat_embedding import read_orders, verify

HERE = Path(__file__).resolve().parent
ARM = "source_2_0"
ROOT = "p/10"
SCALE = 100_000
INK = "#19394c"
SPATIAL = "#638495"
TIMELIKE = "#b94917"


def style(ax):
    for spine in ("right", "top"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#72838a")
    ax.tick_params(labelsize=9, colors="#405965")
    ax.set_axisbelow(True)
    ax.grid(color="#e2e9ed", lw=0.5)
    ax.set_aspect("equal")


def spatial_view(ax, xyz, root, related):
    # Rotate nothing: this panel simply drops the fitted y coordinate.
    y = xyz[:, 1]
    far, near = y >= 0, y < 0
    for side, color, size in [(far, "#d3dbdf", 9), (near, SPATIAL, 12)]:
        ax.scatter(xyz[side, 0], xyz[side, 2], s=size, color=color, lw=0)
    ax.scatter(xyz[related, 0], xyz[related, 2], s=38, color=TIMELIKE, lw=0.6,
               edgecolors="white", zorder=4)
    ax.scatter(*xyz[root, [0, 2]], marker="*", s=170, facecolor=INK, edgecolor="white",
               lw=0.8, zorder=5)
    ax.annotate("Owner 10", xyz[root, [0, 2]], xytext=(-56, -22),
                textcoords="offset points", fontsize=10, fontweight="bold", color=INK,
                arrowprops=dict(arrowstyle="-", color=INK),
                bbox=dict(fc="white", ec="none", alpha=.92, pad=1))
    ax.set(xlim=(-6,6), ylim=(-6,6), xlabel="Fitted x", ylabel="Fitted z",
           xticks=[-5,0,5], yticks=[-5,0,5])
    style(ax)


def cone_view(ax, events, r, dt, root, related):
    limit = 2.05
    nearby = r <= limit
    if not np.all(nearby[related]) or np.any(dt < 0):
        raise ValueError("The selected root or radius omits a past or related event")
    h = 1.60
    ax.fill_between([0,h], [0,h], [h,h], color="#fff0e6", zorder=0)
    ax.plot([0,h],[0,h], ls="--", color="#92664a", lw=1.2)
    labels = {"s/10/13": (-43,-13), "s/10/97": (5,13),
              "s/10/11": (-29,9), "s/13/15": (-11,11)}
    other = nearby & ~related & (np.arange(len(events)) != root)
    ax.scatter(r[other], dt[other], color=SPATIAL, s=22, edgecolor="white", lw=.5, zorder=2)
    ax.scatter(r[related], dt[related], color=TIMELIKE, s=52, edgecolor="white", lw=.8, zorder=3)
    ax.scatter(0,0, marker="*", s=170, facecolor=INK, edgecolor="white", lw=.8, zorder=3)
    for i in np.flatnonzero(related):
        label = "–".join(events[i].split("/")[1:])
        ax.annotate(label, (r[i],dt[i]), xytext=labels[events[i]], textcoords="offset points",
                    color=TIMELIKE, fontsize=9, fontweight="bold")
    ax.text(.060,1.455,"Timelike future",fontsize=9,color="#86563a")
    ax.text(1.63,.34,"Spacelike",fontsize=9,color=SPATIAL)
    ax.set(xlim=(-.065,limit), ylim=(-.08,h), xlabel="Full spatial separation  ‖Δx‖",
           ylabel="Fitted time difference  Δt", xticks=[0,.5,1,1.5,2], yticks=[0,.5,1,1.5])
    style(ax)
    return int(nearby.sum())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=HERE/"minkowski_certificate.json")
    parser.add_argument("--graphs", type=Path, default=HERE/"primary_orders.json.gz")
    parser.add_argument("--destination", type=Path, default=HERE)
    args = parser.parse_args()
    certificate = json.loads(args.certificate.read_text())
    records, digest = read_orders(args.graphs)
    if digest != certificate["source_graph_sha256"]:
        raise ValueError("Input graphs differ from the fitted event order")
    events = certificate["events"]
    coordinates = np.asarray(certificate["arms"][ARM]["coordinates"], dtype=np.int64)
    audit = verify(records[ARM], events, coordinates)
    if audit != certificate["arms"][ARM]["audit"]:
        raise ValueError("Fitted pair classifications do not match the certificate")
    root = events.index(ROOT)
    offset = coordinates - coordinates[root]
    related = (offset[:,0] > 0) & (offset[:,0]**2 > np.sum(offset[:,1:]**2, axis=1))
    dt = offset[:,0] / SCALE
    r = np.linalg.norm(offset[:,1:], axis=1) / SCALE
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,
                         "axes.labelcolor":INK,"font.size":11,"svg.fonttype":"none"})
    fig = plt.figure(figsize=(13,7.1), facecolor="white")
    fig.text(.072,.945,"An exact embedding of the primary order in flat 3+1 spacetime",
             fontsize=20,fontweight="bold",va="top")
    fig.text(.073,.866,"Reciprocal Seam v2   /   320 observers   /   Double at 8, vacancy at 20",
             fontsize=12,color="#4c6674")
    fig.text(.085,.762,"Spatial projection of all 800 events",fontsize=13,fontweight="bold")
    fig.text(.085,.718,"View along the fitted y axis. Far-side events are pale.",fontsize=10)
    fig.text(.535,.762,"Future cone of owner 10’s preparation",fontsize=13,fontweight="bold")
    fig.text(.535,.718,"The dashed boundary is Δt = ‖Δx‖ in this embedding.",fontsize=10)
    spatial_view(fig.add_axes([.078,.178,.38,.495]), coordinates[:,1:]/SCALE, root, related)
    n_zoom = cone_view(fig.add_axes([.58,.178,.375,.495]), events, r, dt, root, related)
    handles = [Line2D([0],[0], marker=s, color=c, lw=0, markersize=ms,label=lab)
               for s,c,ms,lab in [("*",INK,10,"Owner 10 preparation"),
                                  ("o",TIMELIKE,6,"Four future descendants"),
                                  ("o",SPATIAL,5,"Other events")]]
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(.30,.095),ncol=3,fontsize=9,
               frameon=False,columnspacing=.9,handletextpad=.25)
    fig.text(.535,.085,f"Local view includes {n_zoom} events. Axes show certificate units ÷ 100,000.",
             fontsize=9,color="#4c6674")
    fig.text(.073,.033,f"All {audit['unordered_pairs_checked']:,} pairs give "
             f"{audit['timelike_comparable_pairs']:,} timelike, {audit['spacelike_incomparable_pairs']:,} "
             f"spacelike, {audit['null_pairs']} null. Fitted coordinates supply the units and cone.",
             fontsize=10,color=INK)
    args.destination.mkdir(parents=True,exist_ok=True)
    for suffix in ("png","svg"):
        fig.savefig(args.destination/f"primary_minkowski_embedding.{suffix}",dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
