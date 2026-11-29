"""Draw the four particle comparisons from their recorded probabilities and counts."""
import argparse
from io import BytesIO
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .__main__ import ECHO, HERE, RECEIPT

FIGURE = HERE.parent / "elementary_candidates.svg"
INK = "#182b3a"
NATIVE = "#216369"
CONTROL = "#ad5b31"
OTHER = "#655d83"


def draw():
    result = json.loads(RECEIPT.read_text())
    field = json.loads((HERE / result["field_comparison"]["source"]).read_text())
    echo = json.loads((ECHO / "results.json").read_text())
    plt.rcParams.update({"font.size": 10, "svg.fonttype": "none", "svg.hashsalt": "mv-particle-receivers",
                         "axes.spines.top": False, "axes.spines.right": False, "axes.labelcolor": INK,
                         "text.color": INK, "axes.titlecolor": INK, "axes.edgecolor": "#9aa7ac"})
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 7.6))
    fig.subplots_adjust(left=.17, right=.96, bottom=.12, top=.83, hspace=.95, wspace=.58)
    fig.suptitle("Mamenas-Visser defects and particle signatures", x=.045, y=.97,
                 ha="left", fontsize=20, fontweight="bold")
    fig.text(.045, .902, "Simulated detector records on the registered law and the named comparison apparatus", fontsize=11)
    ax = axes[0, 0]
    address = result["registered_address_comparison"]
    labels = ["Mamenas-Visser", "Quarter-swap control", "Interval Echo"]
    for idx, (label, key, color) in enumerate(zip(labels, ("native", "quarter_swap", "interval_echo"),
                                                  (NATIVE, CONTROL, OTHER), strict=True)):
        prob = address[key]["count"] / address["trials_per_law"]
        ax.barh(idx, prob, color=color, height=.43)
        ax.plot(prob, idx, "o", color=color, ms=5, clip_on=False)
        ax.text(prob + .018, idx, f"{100 * prob:.1f}%", va="center", fontsize=10)
    ax.set(yticks=range(3), yticklabels=labels, xlim=(0, .64), ylim=(2.55, -.55),
           xlabel="Arrival fraction per launch")
    ax.set_title("Does the exception cross the seam?", loc="left", pad=12, fontweight="bold")

    ax = axes[0, 1]
    data = result["colour"]["singlet_return"]
    keys = ("same_representation_pair", "representation_and_conjugate", "alternating_triple")
    for j, (key, label, color) in enumerate((("native", "Native turn", NATIVE),
                                              ("common_colour_phase_control", "With colour phase", CONTROL))):
        vals = [data[key][k]["yes"] / result["shots_per_particle_bank"] for k in keys]
        ax.bar(np.arange(3) + (j - .5) * .32, vals, .31, color=color, label=label)
    ax.set(xticks=range(3), xticklabels=["Same pair", "Conjugate pair", "Triple"],
           ylim=(0, 1.05), yticks=[0, .5, 1], ylabel="Return fraction")
    ax.legend(loc="upper left", bbox_to_anchor=(0, -.17), ncol=2, frameon=False, fontsize=9)
    ax.set_title("Which common turns preserve a singlet?", loc="left", pad=12, fontweight="bold")

    ax = axes[1, 0]
    spectrum = result["spectroscopy"]
    lo, hi = spectrum["range_across_both_sector_triplets"]
    ax.plot([lo, hi], [0, 0], "|-", color=NATIVE, ms=12, lw=3)
    ax.text(hi * 1.07, 0, f"{lo:.2f}–{hi:.2f}", va="center")
    for y, value, color in ((1, echo["rest_energy_ratio"]["native"], OTHER),
                            (2, spectrum["charged_lepton_PDG_ratio"], INK)):
        ax.plot(value, y, "o", color=color)
        ax.text(value * (1.07 if y == 1 else .92), y, f"{value:.3f}",
                ha="left" if y == 1 else "right", va="center")
    ax.set_xscale("log")
    ax.set(xlim=(1, 22), ylim=(2.5, -.6), yticks=[0, 1, 2],
           yticklabels=["Local seam levels", "Interval Echo bands", "Measured leptons"],
           xlabel="Heavy–light / middle–light spacing")
    ax.set_xticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
    ax.set_title("Can three levels fit the lepton masses?", loc="left", pad=12, fontweight="bold")

    ax = axes[1, 1]
    sizes = [r["size"] for r in field["fourier_refinements"]]
    errors = [max(m["operator_error_at_one"] for m in r["modes"]) for r in field["fourier_refinements"]]
    ax.loglog(sizes, errors, "o-", color=CONTROL, lw=2)
    ax.set(xticks=sizes, xticklabels=[str(n) for n in sizes], ylim=(.006, 1.4),
           yticks=[.01, .1, 1], yticklabels=["0.01", "0.1", "1"],
           xlabel="Sites per spatial period", ylabel="Largest propagator error")
    ax.minorticks_off()
    ax.text(sizes[-1] * .95, errors[-1] * .77, f"{errors[-1]:.4f}", ha="right")
    ax.set_title("Dirac propagation with the spatial link", loc="left", pad=12, fontweight="bold")
    for ax in axes.flat:
        ax.tick_params(length=3, color="#9aa7ac")
    output = BytesIO()
    fig.savefig(output, format="svg", metadata={"Date": None, "Title": "Mamenas-Visser particle comparisons"})
    plt.close(fig)
    return output.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the SVG from the recorded results")
    args = parser.parse_args()
    content = draw()
    if args.write:
        FIGURE.write_bytes(content)
    elif FIGURE.read_bytes() != content:
        raise SystemExit("the figure differs from the particle receipts")
    else:
        print("The figure matches the particle receipts.")


if __name__ == "__main__":
    main()
