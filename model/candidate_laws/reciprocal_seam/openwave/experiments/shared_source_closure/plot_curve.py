"""Render the measured UGC05764 curve and the inner-ring deep-profile forecast."""

import argparse
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .deep_curves import ACCELERATION, DEEP, a0_bounds
from ..modular_shell_response import rings


def render(output):
    _, data = rings.catalogue()
    galaxy = sorted(row for row in data["UGC05764"] if 0 < ACCELERATION*row[3]/row[0] < DEEP)
    anchor, = [row for row in galaxy if row[0] == Q("1.45")]
    target, = [row for row in galaxy if row[0] == Q("2.90")]
    scales = a0_bounds(anchor, 5)
    def forecast(row, scale):
        return sqrt(float(row[3])+sqrt(float(scale*row[0]*row[3])))
    radius = [float(row[0]) for row in galaxy]
    low, high = [[forecast(row, a) for row in galaxy] for a in scales]
    fig, ax = plt.subplots(figsize=(7.6, 4.5), layout="constrained")
    ax.fill_between(radius, low, high, color="#5f9dc2", alpha=0.34, linewidth=0,
                    label="Forecast from 1.45 kpc, five input errors")
    ax.plot(radius, low, color="#3d789d", lw=1)
    ax.plot(radius, high, color="#3d789d", lw=1)
    ax.errorbar(radius, [float(row[1]) for row in galaxy],
                yerr=[float(row[2]) for row in galaxy], fmt="o", capsize=3,
                ms=4.5, lw=1.2, color="#233439", label="SPARC speeds, one quoted error")
    r, v, dv, _ = target
    ax.errorbar(float(r), float(v), yerr=float(5*dv), capsize=6, fmt="none",
                lw=2, color="#a24724", label="Five quoted errors at 2.90 kpc")
    ax.set(xlabel="Galactocentric radius (kpc)", ylabel="Circular speed (km/s)",
           title="UGC 5764 • Can one inner ring predict the outer speed?")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.15)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    fig.savefig(output, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    render(parser.parse_args().output)
