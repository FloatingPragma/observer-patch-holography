"""Draw the two data comparisons from the same rows as the paper tables."""

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
import numpy as np

from posteriors import CUTS, HERE, chains, sample
import polarization

INK = "#162b42"
TEAL = "#00756b"
RUST = "#b3461d"
BLUE = "#305b9b"
GREY = "#667588"
FINAL = HERE / "figures"


def axis(ax):
    ax.set_axisbelow(True)
    ax.grid(color="#dce3ea", lw=.65)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#a1b0bd")
    ax.tick_params(length=3, color="#a1b0bd", pad=4)


def cross():
    ell, _, _, y, cov, templates, _ = polarization.data()
    n = len(ell)
    obs = y[-n:]
    ref, slope = [polarization.predict(cov, y, templates[label], n)[1]
                  for label in polarization.LABELS]
    figure, (ax, res) = plt.subplots(2, 1, sharex=True, figsize=(8.1, 5.35),
                                     gridspec_kw=dict(height_ratios=[2.45, 1]))
    figure.subplots_adjust(left=.12, bottom=.125, top=.9, right=.965, hspace=.09)
    for panel in (ax, res):
        axis(panel)
    marginal = np.sqrt(np.diag(cov)[-n:])
    ax.axhline(0, color="#8495ac", lw=.85)
    ax.errorbar(ell, obs, yerr=marginal, fmt="o", color=INK, ecolor="#8194a8", ms=2.6,
                lw=.9, capsize=0, label="Planck", zorder=1)
    ax.plot(ell, ref[0], color=TEAL, lw=2.3, label=r"Reference $n_s=0.9649$")
    ax.plot(ell, slope[0], "--", dashes=(4, 2.3), color=RUST, lw=1.35, label=r"OPH tilt $n_s=0.96602$")
    handles, labels = ax.get_legend_handles_labels()
    figure.legend([handles[i] for i in (2, 0, 1)], [labels[i] for i in (2, 0, 1)], loc="upper center",
                  ncol=3, bbox_to_anchor=(.54, .997), frameon=False, borderaxespad=.5)
    ax.set_ylabel(r"$D_\ell^{TE}$  ($\mu$K$^2$)")
    ax.set_ylim(-153, 150)
    ax.set_yticks([-120, -60, 0, 60, 120])
    res.axhspan(-1, 1, color="#e4f2ef", zorder=-2)
    res.axhline(0, color=TEAL, lw=.85)
    residual = (obs - slope[0]) / np.sqrt(np.diag(slope[1]))
    res.scatter(ell, residual, s=8, color=INK)
    res.set_ylabel("Residual / SD")
    res.set_xlim(90, 1510)
    res.set_xticks(np.arange(100, 1501, 200))
    res.set_ylim(-max(3.6, max(abs(residual))+.32), max(3.6, max(abs(residual))+.32))
    res.set_yticks([-2, 0, 2])
    res.set_xlabel(r"Angular multipole $\ell$")
    figure.savefig(FINAL / "planck-cross.png", dpi=270)
    plt.close(figure)


def sky(summary):
    t = summary["target"]
    fig, (ax, ratio) = plt.subplots(1, 2, figsize=(8.5, 4.6), gridspec_kw=dict(width_ratios=[1.57, 1]))
    fig.subplots_adjust(left=.1, bottom=.16, top=.815, right=.98, wspace=.34)
    for panel in (ax, ratio):
        axis(panel)
    colors = [BLUE, TEAL, RUST]
    labels = ["CMB", "CMB + DESI DR2", "P-ACT-LB"]
    for (key, group), color in zip(summary["groups"].items(), colors, strict=True):
        entry = group["primary"]
        point = [entry["ns"]["mean"], entry["omega_Lambda"]["mean"]]
        evals, evecs = np.linalg.eigh(entry["covariance"])
        angle = np.rad2deg(np.arctan2(*evecs[:, 1][::-1]))
        for p in (.95, .68):
            radii = np.sqrt(-2*np.log(1-p) * evals)
            ax.add_patch(Ellipse(point, 2*radii[1], 2*radii[0], angle=angle,
                                 edgecolor=color, facecolor=matplotlib.colors.to_rgba(color, .065),
                                 lw=1.25, ls="-" if p == .68 else (0, (3, 2))))
        ax.scatter(*point, s=12, color=color)
        _, w, ns, _, v = sample(chains(key), CUTS[key][0])
        r = (1-ns)*v / t["product"]
        bins = np.arange(.4, 1.621, .02)
        height, edges = np.histogram(r, bins=bins, weights=w / w.sum() / .02)
        ratio.stairs(height, edges, color=color, linewidth=1.45)
    ns = np.linspace(.951, .985, 450)
    ax.plot(ns, t["product"] / (1-ns), color=INK, lw=1.5, zorder=3)
    ax.scatter(t["ns"], t["omega_Lambda"], color=INK, marker="*", s=188, edgecolor="white", linewidth=.7, zorder=5)
    ax.set_xlim(.952, .984)
    ax.set_xticks([.955, .96, .965, .97, .975, .98])
    ax.set_ylim(.287, .342)
    ax.set_yticks([.29, .30, .31, .32, .33, .34])
    ax.set_xlabel(r"Scalar tilt $n_s$")
    ax.set_ylabel(r"Vacuum density $\Omega_\Lambda h^2$")
    ratio.axvline(1, color=INK, lw=1.5)
    ratio.set_xlim(.48, 1.46)
    ratio.set_xticks([.6, .8, 1, 1.2, 1.4])
    ratio.set_ylim(0, max(4.8, ratio.get_ylim()[1]))
    ratio.set_yticks(range(5))
    ratio.set_xlabel(r"Common-area ratio $R$")
    ratio.set_ylabel("Posterior density")
    handles = [Line2D([0], [0], color=c, lw=2, label=l) for c, l in zip(colors, labels)]
    handles += [Line2D([0], [0], color=INK, lw=1.5, label="Common area"),
                Line2D([0], [0], color=INK, marker="*", ms=12, lw=0, label="Fixed area")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, 1.005), ncol=5,
               columnspacing=1.1, handlelength=1.4, handletextpad=.45, borderaxespad=1, frameon=False)
    fig.savefig(FINAL / "common-area.png", dpi=270)
    plt.close(fig)


def render(results):
    FINAL.mkdir(exist_ok=True)
    with plt.rc_context({"font.size": 10.7, "font.family": "DejaVu Sans", "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "xtick.labelsize": 9.6, "ytick.labelsize": 9.6, "legend.fontsize": 10.1}):
        cross()
        sky(results["posteriors"])
