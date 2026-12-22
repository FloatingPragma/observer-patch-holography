"""Render the radar compatibility intervals and the held long-distance returns."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, PercentFormatter, ScalarFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = {"deep": "#14667a", "haar": "#a24725"}
NAMES = {"deep": "Aligned", "haar": "Random complex"}


def make():
    radar = json.loads((HERE / "ranging.json").read_text())
    coarse = json.loads((HERE / "coarse_grain.json").read_text())
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "svg.hashsalt": "mv-expansion-formation",
        }
    )
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10.4, 4.3), layout="constrained", width_ratios=(0.95, 1.2)
    )
    fig.set_constrained_layout_pads(w_pad=0.15, h_pad=0.13, wspace=0.10)
    names = []
    for i, p in enumerate(radar["populations"][2:]):
        for j, key in enumerate(("lower_witness", "upper_witness")):
            datum = p["one_hop_all_shape_test"][1][key]
            lo, hi = datum["allowed_scale_ratio"]
            y = 3 - 2 * i - j
            color = COLORS[p["family"]]
            left.hlines(y, lo, hi, color=color, linewidth=5)
            left.plot(
                [lo, hi], [y, y], marker="|", ls="none", color=color, markersize=13
            )
            names.append((y, " → ".join(map(str, datum["stations"]))))
    left.axvline(1, color="#888", ls="--", lw=1, zorder=0)
    left.set_xscale("log")
    left.set_xlim(0.34, 5.2)
    left.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"])
    left.xaxis.set_minor_formatter(NullFormatter())
    left.set_yticks([a for a, _ in names], [b for _, b in names])
    left.set_ylim(-0.7, 3.7)
    left.set_xlabel("Effective scale ratio, opportunity 8 / 2")
    left.set_title("Four individual gateways", loc="left", weight="bold", pad=13)
    epochs = coarse["launch_epochs"]
    for f, v in coarse["panels"]["whole_board"]["by_preparation"].items():
        shell = v["12"]
        vals = np.array(shell["charts"]["static"]["ratios_to_epoch2"]) - 1
        right.plot(
            epochs,
            vals,
            marker="o" if f == "deep" else "s",
            markersize=5,
            lw=1.8,
            color=COLORS[f],
            label=f"{NAMES[f]} · {shell['held']} held emitters",
        )
    right.axhline(0, color="#888", ls="--", lw=1, zorder=0)
    right.set_xscale("log", base=2)
    right.set_xticks([2, 4, 8, 16, 32, 64, 96])
    right.xaxis.set_major_formatter(ScalarFormatter())
    right.set_ylim(-0.0105, 0.0105)
    right.set_yticks([-0.01, -0.005, 0, 0.005, 0.01])
    right.yaxis.set_major_formatter(PercentFormatter(1, decimals=1))
    right.grid(axis="y", color="#e2e4e4", lw=0.6)
    right.set_xlabel("Launch sweep")
    right.set_ylabel("Mean echo time change since sweep 2")
    right.set_title("Round trips across 12 links", loc="left", weight="bold", pad=13)
    right.legend(loc="upper left", frameon=False, fontsize=9)
    fig.savefig(HERE / "expansion-records.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    make()
