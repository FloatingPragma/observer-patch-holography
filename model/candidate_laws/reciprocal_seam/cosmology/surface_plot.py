"""Draw exact finite formation rates in the complete and Level 202 records."""

import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

HERE = Path(__file__).resolve().parent


def draw(data, dest):
    plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "#071115",
                         "axes.facecolor": "#071115", "axes.labelcolor": "#d9f7f7", "text.color": "#d9f7f7",
                         "xtick.color": "#bdd4d9", "ytick.color": "#bdd4d9", "axes.edgecolor": "#38555b",
                         "font.size": 10})
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.4), layout="constrained",
                               gridspec_kw={"width_ratios": [1.05, 1]})
    dot, marked = "#52d9df", "#ffd094"
    rows = [(n.replace("level", "L"), 100*r["formed_share"]) for n, r in data["complete_spheres"].items()]
    ref = 100*data["bulk_rate_check"]["equal_weight_formed_share_from_complete_levels"]
    rows.append(("L202 slice", 100*data["bulk_rate_check"]["largest_level202_reporting_core_formed_share"]))
    for ax in (a, b):
        ax.grid(axis="x", color="#284349", lw=.7)
        ax.axvline(ref, lw=1.4, color="#78b6b9", ls="--")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("Stations with a newly formed half (%)")
    for row, (label, val) in enumerate(rows):
        a.scatter(val, row, s=40, color=marked if label.startswith("L202") else dot, zorder=3)
        a.annotate(f"{val:.3f}", (val, row), (6, 0), textcoords="offset points",
                   va="center", fontsize=9)
    a.set_yticks(range(len(rows)), [r[0] for r in rows])
    a.set(xlim=(6.6, 13.7),ylim=(len(rows)-.4,-.6))
    a.set_title("Different sphere sizes", loc="left", weight="bold")
    for row, sector in enumerate(data["outer_level202_band"]["sectors"]):
        val = 100*sector["formed_share"]
        b.scatter(val, row, s=40, color=marked, zorder=3)
        b.annotate(f"{val:.3f}", (val,row), (6,0), textcoords="offset points", va="center", fontsize=9)
    b.set_yticks(range(6), [f"Sector {i}" for i in range(1,7)])
    b.set(xlim=(8.55,8.61),ylim=(5.6,-.6),xticks=[8.55,8.57,8.59,8.61])
    b.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    b.set_title("Six directions on the same slice (zoom)", loc="left", weight="bold")
    fig.savefig(dest,dpi=128)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=HERE/"surface-statistics.json")
    p.add_argument("--output",type=Path,default=HERE/"surface-statistics.png")
    a=p.parse_args()
    draw(json.loads(a.input.read_text()),a.output)
