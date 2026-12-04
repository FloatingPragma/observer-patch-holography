"""Render the distance and growth checks in the Level 202 comparison receipt."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from level202_bao import linear_growth, predicted_distance_ratios

CYAN = "#64eaef"
AMBER = "#ffbf82"
INK = "#d0e3e6"
MUTED = "#a8c5cb"


def configure_style():
    plt.rcParams.update({
        "figure.facecolor": "#071115", "axes.facecolor": "#071115", "axes.labelcolor": INK,
        "axes.edgecolor": "#6d8f95", "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
        "font.size": 11, "legend.frameon": False,
    })


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#29424a", linewidth=0.7)


def distance_figure(report, output):
    z = np.array(report["redshifts"])
    quantity = np.array(report["quantity"])
    sample = report["DESI_DR2_galaxies_plus_Lyman_alpha_full_shape"]
    observed = np.array(sample["measured_ratios"])
    error = np.sqrt(np.diag(sample["covariance"]))
    fixed = sample["fixed_cases"]
    planck = np.array(fixed["Planck_flat_LCDM"]["predicted_ratios"])
    oph = np.array(fixed["OPH_conditional"]["predicted_ratios"])
    desi = sample["DESI_only_fit_both_parameters"]
    h0, matter = report["fixed_cases_H0_and_matter"]["Planck_flat_LCDM"]
    ruler = report["fiducial_rd_Mpc"]
    grid = np.linspace(0.47, 2.38, 100)

    fig, axes = plt.subplots(2, 1, figsize=(7.1, 5.8), sharex=True, layout="constrained")
    for ax, key, name in zip(axes, ("DH_over_rs", "DM_over_rs"),
                             ("Along the line of sight", "Across the sky"), strict=True):
        style(ax)
        mask = quantity == key
        ax.set_ylabel("Distance vs. Planck (%)")
        ax.set_title(name, loc="left", fontsize=11, pad=7)
        ax.axhline(0, color=MUTED, linestyle=":", linewidth=1.4, label="Planck ΛCDM")
        ax.axhline(100 * (oph[mask][0] / planck[mask][0] - 1), color=AMBER, linewidth=1.7,
                   label="OPH with borrowed sound ruler")
        names = [key] * len(grid)
        profile = predicted_distance_ratios(grid, names, desi["matter_fraction"], desi["H0_times_rd_km_s"])
        standard = predicted_distance_ratios(grid, names, matter, h0 * ruler)
        ax.plot(grid, 100 * (profile / standard - 1), color=MUTED, linestyle="--", linewidth=1.2,
                label="Flat ΛCDM fit to DESI")
        ax.errorbar(z[mask], 100 * (observed[mask] / planck[mask] - 1),
                    yerr=100 * error[mask] / planck[mask], fmt="o", color=CYAN, capsize=3,
                    markersize=4.5, label="DESI distances")
    axes[-1].set(xlabel="Redshift", xticks=[0.5, 1, 1.5, 2, 2.33], xlim=(0.43, 2.43))
    handles, labels = axes[0].get_legend_handles_labels()
    axes[0].legend(handles, labels, fontsize=9, ncol=2, loc="lower right")
    fig.savefig(output, dpi=155)
    plt.close(fig)


def growth_figure(report, output):
    _, matter = report["fixed_cases_H0_and_matter"]["Planck_flat_LCDM"]
    grid = np.linspace(0, 2.33, 140)
    instantaneous_matter = matter * (1 + grid)**3
    acceleration = 1 - 1.5 * instantaneous_matter / (instantaneous_matter + 1 - matter)
    growth = np.prod([linear_growth(matter, z) for z in grid], axis=1) * report["Planck_sigma8_input"]
    measured, uncertainty = report["DESI_consensus_at_z_0p07"]

    fig, axes = plt.subplots(2, 1, figsize=(7.1, 5), sharex=True, layout="constrained")
    for ax in axes:
        style(ax)
    axes[0].plot(grid, acceleration, color=AMBER, linewidth=2, label="OPH and Planck with the same matter share")
    axes[0].axhline(0, color=MUTED, linestyle=":", linewidth=1.2)
    axes[0].axhline(-0.5, color=MUTED, linestyle="--", linewidth=1.2, label="Flat matter-only universe")
    axes[0].set_ylabel("Acceleration / H²")
    axes[0].legend(loc="upper right", fontsize=9, labelcolor=INK)
    axes[1].plot(grid, growth, color=AMBER, linewidth=2, label="Standard growth with Planck normalization")
    axes[1].errorbar(0.07, measured, yerr=uncertainty, fmt="o", color=CYAN, capsize=4,
                    label="DESI nearby galaxies")
    axes[1].set(xlabel="Redshift", ylabel="Clumping rate (fσ₈)", xlim=(-0.04, 2.36))
    axes[1].legend(loc="upper right", fontsize=9, labelcolor=INK)
    fig.savefig(output, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    configure_style()
    data = json.loads(args.receipt.read_text())
    distance_figure(data, args.output / "level202-bao.png")
    growth_figure(data, args.output / "level202-growth.png")
