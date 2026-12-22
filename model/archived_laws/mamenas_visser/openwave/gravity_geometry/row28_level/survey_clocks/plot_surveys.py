"""Plot the original and reweighted vacuum amplitudes with their central 95% intervals."""

from io import BytesIO
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def figure(result):
    other = result["other_surveys_common_CMB"]
    old = result["SDSS_official"]
    cases = [
        ("Sloan · CMB only", old["CMB"], "#64748b"),
        ("Sloan · CMB + full BAO", old["CMB_BAO"], "#64748b"),
        ("Sloan · CMB + BAO excluding Lyα", old["CMB_BAOnoLya"], "#64748b"),
        ("Sloan · BBN + BAO", old["BAOonly_BBN"], "#64748b"),
        ("Modern CMB only", result["CMB_only"], "#26736b"),
        (
            "+ Sloan galaxy & quasar distances",
            other["SDSS_eight_gaussian_distances"],
            "#26736b",
        ),
        (
            "+ DES outside the DESI footprint",
            other["DES_DR2_footprint_removed"],
            "#26736b",
        ),
        ("+ DESI · reweighted CMB", result["DESI_reweighted"], "#b26419"),
        (
            "+ DESI with revised 2026 Lyα",
            other["DESI_replacing_Lyman_alpha_with_2026_full_shape"],
            "#b26419",
        ),
        ("DESI + CMB · original joint chains", result["DESI_released"], "#8c420f"),
    ]
    matplotlib.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "svg.fonttype": "none",
            "svg.hashsalt": "mv-level-202-observer-surveys",
        }
    )
    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    fig.subplots_adjust(left=0.43, right=0.96, top=0.84, bottom=0.15)
    target = result["level202_in_1e_122"]
    ax.axvline(target, color="#2b3645", lw=1.05, ls=(0, (4, 3)))
    for i, (_, row, color) in enumerate(cases):
        lo, hi = row["central95"]
        ax.hlines(i, lo, hi, color=color, lw=2.2)
        ax.scatter(row["mean"], i, color=color, s=31, zorder=3)
    ax.set_yticks(range(len(cases)), [a for a, _, _ in cases])
    ax.invert_yaxis()
    ax.tick_params(axis="y", length=0, pad=9)
    ax.grid(axis="x", color="#e1e5ea", lw=0.65)
    ax.set_axisbelow(True)
    for side in ("left", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#9299a3")
    ax.set_xlabel("Λ × squared Planck length, in units of 10⁻¹²²", labelpad=8)
    fig.text(
        0.04,
        0.952,
        "The level-202 vacuum amplitude across acoustic surveys",
        size=15,
        weight="bold",
    )
    fig.text(
        0.04,
        0.902,
        "Dots give weighted posterior means. Bars span the central 95%. The dashed line is the fixed screen prediction.",
        size=9.7,
    )
    fig.text(
        0.04,
        0.028,
        "Shared microwave data and sky coverage correlate several comparisons. All fits shown use flat, constant-vacuum geometry.",
        size=9,
        color="#454c57",
    )
    out = BytesIO()
    fig.savefig(out, format="svg", metadata={"Date": None})
    plt.close(fig)
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    a = parser.parse_args()
    out = figure(json.loads((HERE / "sky.json").read_bytes()))
    dest = HERE / "survey-comparison.svg"
    if a.write and not dest.exists():
        dest.write_bytes(out)
    if dest.read_bytes() != out:
        raise ValueError("Survey figure differs")
