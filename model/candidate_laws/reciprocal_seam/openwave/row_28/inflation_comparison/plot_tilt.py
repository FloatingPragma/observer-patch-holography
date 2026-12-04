#!/usr/bin/env python3
"""Render the scalar-tilt comparison. Run with Python 3 and matplotlib."""

from argparse import ArgumentParser
from datetime import date
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter


PLANCK = (0.9649, 0.0042)
JOINT = (0.9742582419612366, 0.0033775031447940158)
OPH = 0.9660214956374175
TITLE = "Scalar tilt: two sky fits and a conditional OPH value"
DESCRIPTION = (
    "At the usual pivot 0.05 inverse megaparsecs, Planck 2018 gives 0.9649 ± 0.0042 "
    "(68 percent confidence). The ACT DR6 joint fit with Planck, CMB lensing and DESI "
    "Year 1 BAO gives 0.97425824 ± 0.00337750 (weighted posterior mean and one standard "
    "deviation). The conditional OPH value 0.9660214956 is a dashed vertical line and "
    "has no observational error bar. The fits share data."
)
SOURCES = (
    "Planck 2018 X: https://arxiv.org/abs/1807.06211; "
    "ACT DR6 P-ACT-LB: https://arxiv.org/abs/2503.14452; "
    "weighted chain audit: https://github.com/FloatingPragma/observer-patch-holography/"
    "blob/main/code/cosmology/tilt_posterior/README.md; "
    "conditional OPH frozen branch: https://github.com/FloatingPragma/observer-patch-holography/"
    "blob/main/evidence/custody/falsification/frozen_targets/fz15_2026-10-04/target.md"
)


def render(destination: Path) -> None:
    matplotlib.rcParams.update({
        "font.family": "DejaVu Sans",
        "svg.fonttype": "path",  # No browser fonts or other assets to fetch.
        "svg.hashsalt": "oph-inflation-scalar-tilt",
    })
    bg = "#fcfcfa"
    ink = "#172538"
    note = "#34455b"
    blue = "#12536b"
    orange = "#9a390b"
    grid = "#d9e1e6"
    fig = plt.figure(figsize=(7.4, 5.30), facecolor=bg)
    ax = fig.add_axes([0.10, 0.28, 0.83, 0.40], facecolor=bg)
    ax.set(xlim=(0.958, 0.980), ylim=(0, 2))
    ax.xaxis.set_major_locator(FixedLocator([.96, .965, .97, .975, .98]))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
    ax.set_yticks([])
    ax.tick_params(axis="x", length=4, color=ink, labelcolor=ink, labelsize=13, pad=5)
    ax.grid(axis="x", color=grid, linewidth=1)
    for key, spine in ax.spines.items():
        spine.set_visible(key == "bottom")
        spine.set_color(ink)
    ax.axvline(OPH, color=orange, linestyle=(0, (4, 3)), linewidth=2.1, zorder=2)

    for (mu, sd), y, marker in [(PLANCK, 1.48, "o"), (JOINT, 0.58, "s")]:
        ax.errorbar(mu, y, xerr=sd, fmt=marker, color=blue, ecolor=blue,
                    markersize=8, elinewidth=2.65, capsize=6, capthick=2, zorder=3)

    fig.text(.07, .907, "Scalar tilt", color=ink, fontsize=27, fontweight="bold")
    fig.text(.07, .833, "How initial fluctuations change with scale", color=note, fontsize=17)
    legend = fig.add_axes([.07, .731, .095, .026], facecolor=bg)
    legend.plot([0, 1], [.5, .5], color=orange, linestyle=(0, (4, 3)), linewidth=2.1)
    legend.set_axis_off()
    fig.text(.172, .731, "Conditional OPH ≈ 0.96602", color=orange,
             fontsize=18, fontweight="bold")

    for y, name, value in [
        (1.90, "Planck 2018", "0.9649 ± 0.0042"),
        (0.99, "ACT DR6 + Planck + DESI Y1", "0.9743 ± 0.0034"),
    ]:
        for x, text, ha, weight in [(0, name, "left", "bold"), (0.997, value, "right", "normal")]:
            ax.text(x, y, text, ha=ha, va="center", fontsize=15.5, color=ink,
                    fontweight=weight, transform=ax.get_yaxis_transform(), zorder=4,
                    bbox={"facecolor": bg, "edgecolor": "none", "pad": 2.2})

    fig.text(.50, .153, "Scalar spectral index nₛ at k* = 0.05 Mpc⁻¹",
             color=ink, fontsize=15, ha="center")
    fig.text(.07, .088, "Bars: Planck 68% interval; joint fit ±1 posterior SD.",
             color=note, fontsize=12.5)
    fig.text(.07, .039, "Both fits assume ΛCDM, share data and include lensing.",
             color=note, fontsize=12.5)

    fig.savefig(destination, format="svg", facecolor=bg, metadata={
        "Title": TITLE,
        "Description": DESCRIPTION,
        "Source": SOURCES,
        "Date": date(2026, 12, 4).isoformat(),
    })
    plt.close(fig)

    # SVG text paths remain crisp. The labelled root provides a readable alternative.
    svg = destination.read_text(encoding="utf-8")
    svg = svg.replace(f" <title>{escape(TITLE)}</title>\n", "", 1)
    opening_tag_end = svg.index(">", svg.index("<svg"))
    svg = (svg[:opening_tag_end] + ' role="img" aria-labelledby="ophTiltTitle ophTiltDesc">'
           + f'\n<title id="ophTiltTitle">{escape(TITLE)}</title>'
           + f'\n<desc id="ophTiltDesc">{escape(DESCRIPTION)}</desc>'
           + svg[opening_tag_end + 1:])
    destination.write_text(svg, encoding="utf-8")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?",
                        default=Path(__file__).with_name("oph-inflation-scalar-tilt.svg"))
    render(parser.parse_args().output)
