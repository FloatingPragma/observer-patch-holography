"""Draw the posterior intervals and the corresponding two-clock test."""

import argparse
from io import BytesIO
import json
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "svg.fonttype": "none",
        "svg.hashsalt": "oph-202-observer-records",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#718088",
    }
)


def draw():
    standard = json.loads((HERE / "survey-chains.json").read_text())
    extra = json.loads((HERE / "cmb-reweight.json").read_text())
    target = standard["level202_in_1e_122"]
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(12, 5.6), gridspec_kw={"width_ratios": [1.15, 1]}
    )
    fig.subplots_adjust(left=0.209, right=0.972, top=0.805, bottom=0.17, wspace=0.36)
    fig.suptitle(
        "What changes the inferred cosmological constant?",
        x=0.025,
        y=0.985,
        ha="left",
        fontsize=18,
        fontweight="bold",
        color="#172d3a",
    )
    std = "#2d526d"
    changed = "#00745e"
    line = "#9d552e"
    entries = [
        ("CMB only", "cmb_only"),
        ("BAO + primordial abundances", "bao_primordial_abundances"),
        ("BAO + CMB", "bao_cmb_baseline"),
        ("Omit four-point CMB lensing", "bao_cmb_no_four_point"),
        ("Use Plik microwave spectra", "bao_cmb_plik"),
    ]
    stacks = []
    for label, key in entries:
        v = standard["comparisons"][key]
        stacks.append((label, v["Lambda_lP2_mean_in_1e_122"], v["central_95"], std))
    for label, key in [
        ("Fit the spectral exponent", "BAO_and_CMB"),
        ("Supernova clock, Gaussian error", "plus_DES_width"),
        (
            "Supernova clock, bounded drift",
            "plus_DES_width_uniform_positive_population_bias",
        ),
    ]:
        v = extra["free_b"][key]
        stacks.append((label, v["mean"], v["central95"], changed))
    y = [6.3, 5.3, 4.3, 3.3, 2.3, 0.8, -0.2, -1.2]
    for pos, (_, m, (lo, hi), color) in zip(y, stacks, strict=True):
        a.plot([lo, hi], [pos, pos], lw=3, color=color, solid_capstyle="round")
        a.plot(m, pos, "o", color=color, ms=6)
    a.axvline(target, ls="--", color=line, lw=1.6, zorder=0)
    a.text(target - 0.003, 6.89, "Level 202", ha="right", color=line, fontsize=9)
    a.axhline(1.55, color="#dbe0e2", lw=1)
    a.set(
        yticks=y,
        yticklabels=[r[0] for r in stacks],
        xlim=(2.64, 3.17),
        ylim=(-1.85, 7.2),
    )
    a.tick_params(axis="y", length=0, pad=8)
    a.spines["left"].set_visible(False)
    a.set_xlabel(r"Vacuum amplitude  $10^{122}\,\Lambda\ell_{\rm P}^{2}$")
    a.set_title(
        "Means and central 95% posterior intervals", loc="left", fontsize=11, pad=12
    )
    fits = extra["level_conditioned_by_HLambda_kernel_km_s_Mpc"]["0.025"][
        "BAO_and_full_CMB"
    ]
    s = np.linspace(0, 2.33, 300)
    lo, hi = fits["interval_68"]
    b.fill_between(
        s, (1 + s) ** (lo - 1), (1 + s) ** (hi - 1), color=changed, alpha=0.16
    )
    b.plot(
        s,
        (1 + s) ** (fits["best"] - 1),
        color=changed,
        lw=2.6,
        label="Level 202 with fitted exponent",
    )
    b.axhline(1.0, color=std, ls="--", lw=1.5, label="Ordinary time dilation")
    b.plot([1], [fits["ratio_at_s1"]], "o", color=changed)
    b.annotate(
        f"{fits['ratio_at_s1']:.4f} at redshift 1",
        (1, fits["ratio_at_s1"]),
        (0.52, 0.9835),
        fontsize=9,
        color=changed,
        arrowprops={"arrowstyle": "-", "color": changed, "lw": 0.9},
    )
    b.set(
        xlim=(0, 2.33),
        ylim=(0.977, 1.003),
        xlabel="Measured spectral redshift",
        ylabel="Duration stretch / spectral-period stretch",
    )
    b.set_title(
        "The distant observer’s two-clock comparison", loc="left", fontsize=11, pad=12
    )
    b.grid(axis="y", lw=0.55, alpha=0.32)
    b.legend(loc="lower left", frameon=False, fontsize=8)
    fig.text(
        0.025,
        0.025,
        "The spectral exponent is fitted to the data. The shaded band shows the conditional 68% interval from BAO + CMB.",
        color="#48565e",
        fontsize=9,
    )
    buf = BytesIO()
    fig.savefig(
        buf,
        format="svg",
        metadata={"Date": None, "Title": "Level 202 and observer clock comparisons"},
    )
    plt.close(fig)
    return buf.getvalue()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    rendered = draw()
    dest = HERE / "observer-comparison.svg"
    if args.write:
        dest.write_bytes(rendered)
    elif dest.read_bytes() != rendered:
        raise ValueError("The observer comparison figure changed")
    print("Verified the figure against the numerical results.")
