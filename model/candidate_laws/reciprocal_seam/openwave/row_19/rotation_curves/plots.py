"""Draw every catalogue row and the two example panels for the manuscript."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
INK, GREEN, ORANGE, PALE = "#17263d", "#006e73", "#ba491a", "#d3ecea"
META = {"CreationDate": None, "ModDate": None}
plt.rcParams.update(
    {
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": "#93a4b5",
        "pdf.fonttype": 42,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def panel(ax, galaxy, rows, small):
    r = [float(x["radius_kpc"]) for x in rows]
    speed = [float(x["speed_km_s"]) for x in rows]
    err = [float(x["error_km_s"]) for x in rows]

    def values(column):
        return [float(x[column] or "nan") for x in rows]

    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e1e6ec", linewidth=0.6)
    ax.fill_between(
        r, values("geometry_low_km_s"), values("geometry_high_km_s"), color=PALE
    )
    ax.plot(r, values("retention_km_s"), color=GREEN, linewidth=1.45)
    ax.plot(r, values("baryons_km_s"), color=ORANGE, linestyle="--", linewidth=1.2)
    ax.errorbar(
        r,
        speed,
        err,
        color=INK,
        marker="o",
        markersize=2.6 if small else 3.5,
        linewidth=0.65,
        markeredgewidth=0.55,
        linestyle="none",
        capsize=1.1,
    )
    if any(x["selection"] == "quality_or_inclination" for x in rows):
        galaxy += "  *"
    if any(x["selection"] == "outward_baryons" for x in rows):
        galaxy += "  †"
    ax.set_title(galaxy, loc="left", fontsize=10 if small else 11, weight="bold", pad=5)
    ax.set_xlim(0, max(r) * 1.05)
    ax.set_ylim(bottom=0, top=ax.get_ylim()[1] * 1.03)
    ax.yaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
    ax.xaxis.set_major_locator(MaxNLocator(4, min_n_ticks=3))
    ax.tick_params(axis="both", which="major", labelsize=8 if small else 9, length=2)


def key(fig, y, cols):
    handles = [
        Line2D(
            [],
            [],
            color=INK,
            marker="o",
            markersize=3,
            linestyle="none",
            label="SPARC speed ± error",
        ),
        Line2D([], [], color=ORANGE, linestyle="--", label="Baryons alone"),
        Line2D([], [], color=GREEN, label="Conditional curve"),
        Patch(color=PALE, label="Geometry range"),
    ]
    fig.legend(
        handles=handles,
        ncol=cols,
        loc="center",
        bbox_to_anchor=(0.5, y),
        handlelength=1.6,
        columnspacing=1.4,
        frameon=False,
        fontsize=9,
    )


def main():
    grouped = defaultdict(list)
    with (HERE / "rings.csv").open() as f:
        for row in csv.DictReader(f):
            grouped[row["galaxy"]].append(row)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.15))
    fig.subplots_adjust(left=0.09, right=0.985, bottom=0.17, top=0.77, wspace=0.23)
    for ax, name in zip(axes, ["NGC3198", "ESO563-G021"]):
        panel(ax, name, grouped[name], False)
        ax.set_xlabel("Radius (kpc)")
    axes[0].set_ylabel("Circular speed (km/s)")
    key(fig, 0.94, 4)
    fig.savefig(HERE / "examples.pdf", metadata=META)
    plt.close(fig)
    names = sorted(grouped)
    with PdfPages(
        HERE / "rotation_curves.pdf",
        metadata={
            **META,
            "Title": "Disk rotation curves from SPARC and a conditional overlap response",
        },
    ) as pdf:
        # Twelve panels per page, alphabetized. Use the final space for the key.
        for start in range(0, len(names), 12):
            fig, axes = plt.subplots(4, 3, figsize=(9.6, 12))
            fig.subplots_adjust(
                left=0.081,
                right=0.96,
                bottom=0.113,
                top=0.856,
                wspace=0.27,
                hspace=0.49,
            )
            fig.text(0.045, 0.957, "Galaxy rotation curves", weight="bold", fontsize=18)
            fig.text(
                0.955,
                0.962,
                f"SPARC    /    {start // 12 + 1:02d} of 15",
                ha="right",
                color=GREEN,
                weight="bold",
                fontsize=10,
            )
            fig.text(
                0.046,
                0.928,
                "The green line assumes a horizon acceleration scale and exponential recovery. "
                "Neither is determined by the guard measurements.",
                fontsize=9,
            )
            key(fig, 0.898, 4)
            page = names[start : start + 12]
            for idx, ax in enumerate(axes.flat):
                if idx >= len(page):
                    ax.set_visible(False)
                    continue
                name = page[idx]
                panel(ax, name, grouped[name], True)
            fig.text(
                0.021,
                0.483,
                "Circular speed (km/s)",
                rotation=90,
                va="center",
                fontsize=11,
            )
            fig.text(
                0.526,
                0.075,
                "Radius at catalogue distance (kpc)",
                ha="center",
                fontsize=11,
            )
            fig.text(
                0.046,
                0.044,
                "Shading varies distance and inclination by two quoted errors. "
                "All rings in a galaxy share one scale factor. Lines join tabulated radii.",
                fontsize=8.5,
            )
            fig.text(
                0.046,
                0.025,
                "* Outside the quality or inclination cut.    "
                "† Two inner rings have outward net baryon force.    "
                "Data from Lelli, McGaugh & Schombert (2016).",
                fontsize=8.5,
            )
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    main()
