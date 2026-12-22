"""Plot the pre-release stock prediction and independent packet measurements."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from .__main__ import HERE, STOCKS, SIZES, TICKS, CENTRE, velocity_forecast
from ..sphere_effort.seam_spectrum import expected_angle


def main():
    data = json.loads((HERE / "results.json").read_text())["panels"]
    coeffs = [
        next(
            r["coefficients_A_B"]
            for r in json.loads(STOCKS.read_text())["results"][0]["panels"]
            if r["sector"] == i and r["commutator"]
        )
        for i in range(2)
    ]
    size = max(SIZES)
    q = CENTRE * 2 * np.pi / size
    colours = ["#136553", "#9a4f26"]
    fig, (phase, kick) = plt.subplots(1, 2, figsize=(10.8, 4.8), layout="constrained")
    for ax in (phase, kick):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d8dfdf", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.set_xlabel("Booked squared mismatch  Φ")
        ax.set_xlim(0.03, 2.01)
        ax.set_xticks([0.16, 0.64, 1.44, 1.90])
    phase.set_title("Angular advance at the seam", loc="left", fontsize=13)
    kick.set_title("Response of the released packet", loc="left", fontsize=13)
    phase.set_ylabel("Radians per accepted tick")
    kick.set_ylabel("Change in speed per unit momentum¹")
    kick.set_yscale("symlog", linthresh=0.4, linscale=0.8)
    kick.set_yticks(
        [-0.25, 0, 0.25, 1, 3, 10], labels=["−0.25", "0", "0.25", "1", "3", "10"]
    )
    kick.axhline(0, color="#657977", lw=0.9)
    xs = np.linspace(0.09, 1.97, 200)
    for sector, colour in enumerate(colours):
        gaps = [expected_angle(phi, coeffs[sector], True) for phi in xs]
        phase.plot(xs, gaps, color=colour, lw=1.7)
        kick.plot(
            xs,
            [velocity_forecast(size, g, TICKS) / q for g in gaps],
            color=colour,
            lw=1.7,
        )
    for row in data:
        if not row["routed"] or row["gap_from_booked_stock"] == 0:
            continue
        colour = colours[row["sector"]] if row["commutator"] else "#435d95"
        readings = row["meshes"][str(size)]["labs"]
        for i, lab in enumerate(readings):
            marker = ("o", "s")[i] if row["commutator"] else "^"
            appearance = dict(
                marker=marker,
                ms=4.5,
                linestyle="none",
                mec=colour,
                mfc=colour if not i else "white",
                color=colour,
            )
            x = row["booked_phi"] + (i - 0.5) * 0.019
            phase.plot(x, row["gap_from_three_axis_counts"][i], **appearance)
            y = lab["finite_curvature"]
            lo, hi = lab["curvature_joint_interval"]
            kick.errorbar(x, y, yerr=[[y - lo], [hi - y]], capsize=2, **appearance)
    marks = [
        Line2D([], [], color=colours[0], label="First triplet"),
        Line2D([], [], color=colours[1], label="Second triplet"),
        Line2D(
            [], [], marker="^", color="#435d95", ls="none", label="Commutator removed"
        ),
    ]
    phase.legend(handles=marks, frameon=False, fontsize=9, loc="upper left")
    fig.text(
        0.11,
        -0.06,
        "¹ Site, accepted tick and ℏ set to one. Paired points are independent readers; bars give joint 99% counting intervals.",
        fontsize=9,
        color="#394443",
    )
    fig.savefig(HERE / "response.png", dpi=165, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
