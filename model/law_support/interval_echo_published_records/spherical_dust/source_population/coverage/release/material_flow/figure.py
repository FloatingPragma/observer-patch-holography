"""Plot the measured tracer-order witnesses and observed isolated-lens mass budgets."""

import json
from fractions import Fraction
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw():
    matched = json.loads((HERE / "analysis.json").read_bytes())["matched"]
    sky = json.loads((HERE / "lenses.json").read_bytes())
    mpl.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "oph-tracer-work",
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "pdf.fonttype": 42,
            "axes.spines.right": False,
            "axes.spines.top": False,
        }
    )
    fig, (lab, lens) = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
    blue, red = "#135f71", "#a04626"
    for q, colour, marker in (("15/8", blue, "o"), ("31/16", red, "s")):
        component = matched[q]["components"]
        weight = np.linspace(0, 1, 300)
        bound = component["E"][0] - weight * component["surface"][1]
        lab.plot(weight, bound, color=colour, label=f"Enclosed count {q}")
        lab.plot([0, 1], bound[[0, -1]], marker, color=colour, markersize=4)
    lab.set(
        yscale="log",
        title="Work on an enclosed tracer count",
        xlabel="Share of boundary correction removed",
        ylabel="Lower bound on energy gain (native units)",
        xticks=[0, 0.25, 0.5, 0.75, 1],
        ylim=(0.016, 9),
    )
    lab.legend(frameon=False, loc="lower left", fontsize=9)

    groups = (
        ("two_systematic_double_baryons", -0.08, "o", blue, "Two statistical errors"),
        (
            "bonferroni_four_normal_95_double_baryons",
            0.08,
            "s",
            red,
            "Simultaneous 95% normal",
        ),
    )
    index = np.arange(4)
    for name, dx, symbol, colour, label in groups:
        ratios = [
            row["minimum_total_mass_over_allowed_baryons"] for row in sky["cases"][name]
        ]
        lens.scatter(index + dx, ratios, marker=symbol, color=colour, s=32, label=label)
    cap = float(Fraction(sky["mass_storage_bounds"]["universal_fixed_inventory"]))
    lens.axhline(
        cap,
        color="#434343",
        linestyle="--",
        linewidth=1.1,
        label="Fixed inventory ceiling",
    )
    lens.set(
        title="Isolated galaxy lenses at 291.07 kpc",
        xlabel="Upper catalogue log₁₀ baryonic mass (solar units)",
        ylabel="Total mass / doubled baryonic mass",
        xticks=index,
        xticklabels=["10.5", "10.8", "11.1", "11.5"],
        ylim=(0, 10.3),
    )
    lens.legend(
        frameon=False, loc="center left", bbox_to_anchor=(0.02, 0.35), fontsize=8.6
    )
    for axis in (lab, lens):
        axis.grid(axis="y", alpha=0.15)
        axis.set_axisbelow(True)
    fig.savefig(HERE / "material_flow.svg", metadata={"Date": None})
    fig.savefig(
        HERE / "material_flow.pdf", metadata={"CreationDate": None, "ModDate": None}
    )
    plt.close(fig)


if __name__ == "__main__":
    draw()
