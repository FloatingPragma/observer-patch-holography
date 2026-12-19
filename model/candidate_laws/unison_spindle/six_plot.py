"""Plot the longer return window with and without the largest contributor."""

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import chi2

from .clock import HERE


def figure():
    proof = json.loads((HERE / "six_timing.json").read_bytes())["longer"]
    times = json.loads((HERE / "six_times.json").read_bytes())
    ink, muted, teal, orange = "#152e45", "#405e72", "#006e69", "#ad430e"
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#c5d3dd",
            "axes.labelcolor": muted,
            "xtick.color": muted,
            "ytick.color": muted,
            "text.color": ink,
            "axes.axisbelow": True,
            "font.size": 10,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.9))
    fig.subplots_adjust(left=0.063, right=0.976, top=0.77, bottom=0.235, wspace=0.25)
    for ax, heading, title in (
        (a, "01    RETURN THROUGH THE PARTNER", "One sphere changes the final result"),
        (b, "02    TIMING WITH UNKNOWN STRENGTH", "All 32 proposed times remain possible"),
    ):
        ax.text(0, 1.27, heading, transform=ax.transAxes, weight="bold", size=9, color=teal)
        ax.text(0, 1.11, title, transform=ax.transAxes, weight="bold", size=14)
        ax.grid(axis="y", color="#e5edf1")
    for row, label, color in (
        (proof["all"], "Four spheres", teal),
        (proof["omit"]["L2-113093"], "Without L2-113093", orange),
    ):
        a.plot(range(33, 65), row["log_ratio"], lw=2.4, label=label, color=color)
        a.scatter([64], row["log_ratio"][-1], s=34, color=color, zorder=5)
    a.set(
        xlim=(33, 65),
        ylim=(-0.85, 8),
        xticks=[33, 40, 48, 56, 64],
        xlabel="Sender’s active write",
        ylabel="Cumulative log likelihood ratio",
    )
    a.legend(loc="upper left", frameon=False)
    b.plot(range(1, 33), times["common_lag_chi2"], lw=2.5, color=teal)
    b.axhline(chi2.ppf(0.95, 8), color=orange, lw=1.7, ls="--")
    b.text(2, 16, "95% rejection threshold", color=orange, size=10)
    b.set(
        xlim=(1, 32),
        ylim=(0, 18),
        xticks=[1, 8, 16, 24, 32],
        xlabel="Proposed response centroid after write 32 (writes)",
        ylabel="χ² over eight directions",
    )
    fig.text(
        0.063,
        0.052,
        "A positive value favours the calibrated response over removing\nthe sender’s contribution to the partner’s kick at write 32.",
        color=muted,
        size=9,
        linespacing=1.5,
    )
    fig.text(
        0.57,
        0.052,
        "Each tested time uses its own comparison. The window covers\nactive writes 33–64 at homes 0 and 319 on four spheres.",
        color=muted,
        size=9,
        linespacing=1.5,
    )
    fig.savefig(HERE / "six_returns.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    figure()
