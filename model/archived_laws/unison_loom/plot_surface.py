"""Render the fixed 87-write L2-7093 delivery. No fitting or selected epochs.

Use all eight transverse closing coefficients and the cumulative round-band
prediction from the separate loop and load reports. Average in consecutive
thirds, then sum the coefficients times the real harmonics in surface.py.
This is a signed scalar display of the transverse modes, in a supplied
orientation. It is neither a local field strength nor a radial measurement.

Each panel uses the same Mollweide projection and symmetric asinh colour
scale. Errors for a window average propagate the full lower triangular
accumulation matrix including the shared history before the window.
The calculation gives a direction-independent variance since the harmonics
of each complete degree have equal coefficient variance and sum of squares
2*l+1. The two time plots use the fixed polar components, with marginal
95% normal bands for differences. The joint chi-square uses all eight
components and the full temporal covariance. See SURFACE.md.

With --forecast instead, show the first 24 active writes in three equal
windows. Use the calibrated nonlinear link recurrence conditional on the
contrasts and transfers. The forecast drive subtracts the linear response
from the replayed force, so the driven oscillator reproduces that recurrence
on the selected modes. This comparison tests withheld closing reports.
It does not infer a closed oscillator law, fit a dispersion relation or
predict future transfers. Keep the original finite numerical window of
reader.py. The round harmonics display the eight aligned graph modes only.
For this panel the noise calculation uses independent closing errors alone.

Run as a module. Supply --preview PATH for a PNG alongside the chosen SVG.
Maps are embedded rasters. Text and curves are vector.
"""
import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse
from scipy.stats import chi2

from . import surface

KEY = "L2-7093"
INK, SUB, LINE = "#122c40", "#425e70", "#cbd8dd"
TEAL, PALE = "#007365", "#dcefeb"
CMAP = LinearSegmentedColormap.from_list("field", [
    "#102e62", "#205f99", "#549fc3", "#add8de", "#faf9f0",
    "#f7d49a", "#ed985c", "#c04d32", "#7d192c"], N=128)
NORM = AsinhNorm(linear_width=3, vmin=-18, vmax=18)


def measure(d):
    observed = d["y"]
    if observed.shape != (87, 8):
        raise ValueError("expected all 87 active writes and the two complete bands")
    k = d["round"]
    predicted = surface.prediction(d, k)
    means = np.stack([observed, predicted]).reshape(2, 3, 29, 8).mean(axis=2)
    gain = (surface.H*k)**2*d["alpha"]
    weights = np.tri(87).reshape(3, 29, 87).mean(axis=1)
    window_sd = np.sqrt((8/29+np.sum(weights**2, axis=1)*gain.sum())/surface.S)
    point_sd = np.sqrt((1+np.arange(1, 88)[:, None]*gain)/surface.S)
    n, loss = sum(surface.check(d, sl, k)[:2] for sl in (slice(3), slice(3, 8)))
    return means, window_sd, observed-predicted, point_sd, (int(n), loss, chi2.sf(loss, n))


def measure_forecast():
    from . import surface_forecast as model

    info, tape, _, _ = model.receive(surface.HERE/"records"/KEY)
    d = surface.read(KEY)
    inputs = {k: d[k] for k in ("sgn", "V", "k", "j", "x0")}
    contrast = tape["lo"][:24]-tape["hi"][:24]
    m = model.drive(info, contrast, inputs)
    predicted = model.oscillator(inputs, m)[2::3]
    if predicted.shape != (24, 8):
        raise ValueError("expected the fixed 24-write forecast window")
    observed = d["y"][:24]
    means = np.stack([observed, predicted]).reshape(2, 3, 8, 8).mean(axis=2)
    residual = observed-predicted
    point_sd = np.full_like(residual, np.sqrt(1/surface.S))
    window_sd = np.full(3, np.sqrt(8/(8*surface.S)))
    loss = surface.S*np.sum(residual**2)
    n = residual.size
    return means, window_sd, residual, point_sd, (n, loss, chi2.sf(loss, n))


def globe(width=560):
    """Inverse Mollweide coordinates in an ellipse of semiaxes 2 and 1."""
    x, y = np.meshgrid(np.linspace(-2, 2, width), np.linspace(-1, 1, width//2))
    inside = (x/2)**2+y*y <= 1
    t = np.arcsin(y[inside])
    z = (2*t+np.sin(2*t))/np.pi
    longitude = np.pi*x[inside]/(2*np.cos(t))
    r = np.sqrt(1-z*z)
    xyz = np.column_stack([r*np.cos(longitude), r*np.sin(longitude), z])
    return inside, surface.harmonics(xyz)


def map_axes(ax, mask, values):
    raster = np.full(mask.shape, np.nan)
    raster[mask] = values
    image = ax.imshow(raster, origin="lower", extent=(-2, 2, -1, 1), cmap=CMAP,
                      norm=NORM, interpolation="none")
    rim = Ellipse((0, 0), 4, 2, facecolor="none", edgecolor="#597381", lw=.6, zorder=4)
    ax.add_patch(rim)
    image.set_clip_path(rim)
    t = np.linspace(-np.pi/2, np.pi/2, 81)
    for frac in (-2/3, -1/3, 0, 1/3, 2/3):
        ax.plot(2*frac*np.cos(t), np.sin(t), color=INK, alpha=.24, lw=.45)
    for latitude in (-60, -30, 0, 30, 60):
        theta = np.interp(np.sin(np.deg2rad(latitude)), (2*t+np.sin(2*t))/np.pi, t)
        ax.plot([-2*np.cos(theta), 2*np.cos(theta)], [np.sin(theta)]*2,
                color=INK, alpha=.24, lw=.45)
    ax.set(xlim=(-2.02, 2.02), ylim=(-1.02, 1.02))
    ax.set_axis_off()
    return image


def figure(statistics):
    means, sd, residual, noise, (n, loss, tail) = statistics
    count = len(residual)
    window = count//3
    forecast = count == 24
    fig = Figure(figsize=(13.5, 10), facecolor="white")
    def label(x, y, value, size=11, color=INK, **style):
        fig.text(x, y, value, color=color, fontsize=size, va="center", **style)
    def rule(y):
        fig.add_artist(mpl.lines.Line2D([.039, .961], [y, y],
                       transform=fig.transFigure, lw=.8, color=LINE))
    heading = "NONLINEAR FORECAST" if forecast else "SURFACE MEASUREMENTS"
    period = "First 24 active writes" if forecast else "87 active writes"
    label(.04, .962, "UNISON LOOM     /     "+heading, 10, TEAL, weight="bold")
    label(.96, .962, "L2-7093     /     320 homes     /     "+period, 10, SUB, ha="right")
    label(.038, .909, "Loom’s transverse electric field", 26, family="DejaVu Serif")
    label(.04, .863, "Eight dipole and quadrupole coefficients on one angular chart. "
          f"Each map averages {window} consecutive writes.", 12, SUB)
    rule(.835)
    mask, basis = globe()
    signal = basis @ means.reshape(-1, 8).T
    if abs(signal).max() > NORM.vmax:
        raise ValueError("field exceeds the displayed scale")
    for i, x in enumerate((.284, .552, .820)):
        label(x, .804, f"Writes {window*i+1}–{window*(i+1)}", 12, ha="center", weight="bold")
        for j, y in enumerate((.697, .507)):
            ax = fig.add_axes([x-.13, y-.09, .26, .18])
            image = map_axes(ax, mask, signal[:, j*3+i])
        label(x, .398, f"Difference SD    {sd[i]:.2f}", 10, SUB, ha="center")
    inputs = "Contrasts and\ntransfers" if forecast else "Loop reports\nand transfers"
    for y, head, text in ((.697, "Measured", "Closing electric\nreports"),
                          (.507, "Predicted", inputs)):
        label(.04, y+.019, head, 12, weight="bold")
        label(.04, y-.022, text, 10, SUB, linespacing=1.35)
    label(.04, .342, "Stream amplitude", 11, weight="bold")
    label(.04, .318, "Coefficient units  ·  asinh scale", 10, SUB)
    bar = fig.colorbar(image, cax=fig.add_axes([.316, .336, .63, .014]),
                       orientation="horizontal", ticks=[-18, -8, -3, 0, 3, 8, 18])
    bar.ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:g}"))
    bar.ax.tick_params(labelsize=10, colors=SUB, length=3)
    bar.outline.set_visible(False)
    rule(.29)
    label(.04, .259, "Measured minus predicted", 14, weight="bold")
    label(.96, .259, "Shading shows pointwise 95% noise limits", 10, SUB, ha="right")
    writes = np.arange(1, count+1)
    for i, (index, title) in enumerate(((2, "Axial dipole"), (7, "Axial quadrupole"))):
        ax = fig.add_axes([.071+.469*i, .103, .414, .112])
        band = 1.959964*noise[:, index]
        ax.fill_between(writes, -band, band, color=PALE)
        ax.axhline(0, lw=.75, color="#7b9898")
        for x in (window+.5, 2*window+.5):
            ax.axvline(x, color="#94b1b5", lw=.8, ls=(0, (3, 3)))
        ax.plot(writes, residual[:, index], color=INK, lw=1.1, marker="o",
                markersize=2.3, markerfacecolor=TEAL, markeredgewidth=0)
        if forecast:
            ax.set(xlim=(1, count), ylim=(-5, 5), xticks=[1, 4, 8, 12, 16, 20, 24],
                   yticks=[-4, -2, 0, 2, 4])
        else:
            ax.set(xlim=(1, count), ylim=(-11, 11), xticks=[1, 15, 29, 44, 58, 73, 87],
                   yticks=[-10, -5, 0, 5, 10])
        ax.set_title(title, loc="left", color=SUB, size=10, pad=5)
        ax.tick_params(colors=SUB, length=2.5, labelsize=9)
        ax.spines[["top", "right"]].set_visible(False)
        for edge in ("bottom", "left"):
            ax.spines[edge].set_color(LINE)
    label(.51, .056, "Active write at the origin", 10, SUB, ha="center")
    label(.04, .023, "The calibrated nonlinear forecast withholds all loop and closing reports."
          if forecast else "The prediction accumulates loop noise from the first write.", 10, SUB)
    label(.96, .023, f"All eight modes     χ² = {loss:.1f}     df = {n}     p = {tail:.3f}",
          10, SUB, ha="right")
    return fig


def render(preview=None, forecast=False):
    with mpl.rc_context({"svg.hashsalt": "unison-loom-7093", "svg.fonttype": "none",
                         "font.family": "DejaVu Sans", "axes.unicode_minus": True}):
        if forecast:
            fig = figure(measure_forecast())
            name = "loom_forecast.svg"
            desc = ("Measured and predicted stream maps for writes 1–8, 9–16 and 17–24 "
                    "of L2-7093. The nonlinear forecast conditions on opening contrasts "
                    "and transfers. The joint comparison uses 192 withheld coefficients.")
        else:
            fig = figure(measure(surface.read(KEY)))
            name = "loom_surface.svg"
            desc = ("Measured and predicted stream maps for the three consecutive "
                    "thirds of L2-7093. Predicted amplitudes drift as loop noise accumulates. "
                    "The joint comparison uses all 696 coefficients and their covariance.")
        fig.savefig(surface.HERE/name, metadata={
            "Date": None, "Title": "Loom’s transverse electric field", "Description": desc})
        path = surface.HERE/name
        path.write_text("".join(line.rstrip()+"\n" for line in path.read_text().splitlines()))
        if preview:
            fig.savefig(preview, dpi=120)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", type=Path)
    parser.add_argument("--forecast", action="store_true")
    args = parser.parse_args()
    render(args.preview, args.forecast)
