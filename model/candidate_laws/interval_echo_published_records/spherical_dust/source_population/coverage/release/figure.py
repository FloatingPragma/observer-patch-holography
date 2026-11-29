"""Render the released-source profile from the held instrument records."""

from pathlib import Path
import json

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw():
    panel = json.loads((HERE / "transport.json").read_text())["panels"]["80/8"][
        "readings"
    ]["12"]
    geometry = json.loads((HERE / "geometry.json").read_text())
    mpl.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "oph-digits-release",
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 4.4), layout="constrained")
    colors = {"facing": "#886028", "reversed": "#12666b"}
    for mount, offset in (("facing", -0.15), ("reversed", 0.15)):
        data = panel["arms"][mount]
        energy = np.subtract(data["sparse"]["energy"], data["dense"]["energy"])
        shell = np.arange(len(energy))
        left.bar(
            shell + offset,
            energy,
            0.29,
            color=colors[mount],
            label="Published mounting" if mount == "facing" else "Reversed mounting",
        )
        means = np.subtract(data["sparse"]["forecast"], data["dense"]["forecast"])
        left.scatter(
            shell + offset,
            means,
            color="white",
            edgecolor=colors[mount],
            linewidth=0.8,
            s=13,
            zorder=3,
        )
        arms = geometry["arms"][mount]
        x = [r["raw"]["inner_radius"] for r in arms["dense"]]
        source = (
            np.array([r["source"] for r in arms["sparse"]])
            - np.array([r["source"] for r in arms["dense"]])
        ) * 1000
        observed = 1000 * (
            np.array([r["readings"] for r in arms["sparse"]])
            - np.array([r["readings"] for r in arms["dense"]])
        )
        right.plot(
            x,
            source,
            color=colors[mount],
            label="Source" if mount == "facing" else None,
            lw=1.4,
        )
        right.scatter(
            x,
            observed[:, 0],
            marker="o",
            s=37,
            facecolor="white",
            edgecolor=colors[mount],
            linewidth=1.1,
            label="Clock" if mount == "facing" else None,
            zorder=3,
        )
        right.scatter(
            x,
            observed[:, 1],
            marker="+",
            s=22,
            color=colors[mount],
            linewidth=0.9,
            label="Release" if mount == "facing" else None,
            zorder=4,
        )
    for ax in (left, right):
        ax.axhline(0, color="#444444", linewidth=0.65, zorder=0)
        ax.grid(axis="y", alpha=0.13)
        ax.set_axisbelow(True)
    left.set(
        title="Native energy after free transport",
        xlabel="Owner handoffs from the two writers",
        ylabel="Sparse minus dense energy (native units)",
        xticks=[0, 2, 4, 6, 8, 10],
        ylim=(-3.7, 4.3),
    )
    left.legend(loc="upper right", frameon=False, fontsize=9)
    right.set(
        title="Enclosed mass in the captured dust body",
        xlabel="Inner clock radius (spherical model units)",
        ylabel="Mass-length change (×10⁻³)",
        ylim=(-5.8, 5.3),
    )
    right.legend(
        loc="lower right", ncols=3, frameon=False, fontsize=8, handlelength=1.5
    )
    fig.savefig(
        HERE / "released_profile.svg",
        metadata={
            "Date": None,
            "Title": "Released native energy and the corresponding captured spherical mass profile.",
        },
    )
    plt.close(fig)


if __name__ == "__main__":
    draw()
