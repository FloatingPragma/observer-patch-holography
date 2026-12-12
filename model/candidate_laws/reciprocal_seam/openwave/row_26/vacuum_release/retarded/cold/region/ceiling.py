"""Trace-norm bounds for the complete two-quantum response."""

import argparse
import json
from pathlib import Path
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region import (
    disks as d,
)

HERE = Path(__file__).resolve().parent


def spectrum(side):
    f = 4 * np.sin(np.pi * np.arange(side) / side) ** 2
    lam = f[:, None] + f + f[(np.arange(side)[:, None] - np.arange(side)) % side]
    lam[0, 0] = 1
    m = f[:, None] / (36 * lam * np.sqrt(lam * (1 - lam / 36))) / side**2
    return 2 * np.arcsin(np.sqrt(lam) / 6), m


def split(theta, m, N):
    low = theta < 1 / N
    high = ~low
    a = m[low].sum()
    h = theta[high]
    b = m[high]
    middle = 4 * np.sqrt(a * (b / np.sin(h / 2) ** 2).sum())
    large = (b / np.sin(h)).sum()
    bound = d.Q**2 * (N * a + middle + large)
    return dict(low=N * a, cross=middle, high=large, ceiling=bound)


def complete(theta, m, T, band=32):
    # Difference of adjacent weights gives a mixture of rectangular windows.
    w = d.window((T - np.arange(T + 2)) * d.C / (2 * band))
    nz = np.flatnonzero(w[:-1] > w[1:])
    a = np.exp(2j * theta)
    total = np.zeros_like(theta)
    for j in nz:
        total += (w[j] - w[j + 1]) * ((1 - np.power(a, int(j) + 1)) / (1 - a)).imag
    return float(d.Q**2 * (m * total).sum())


def data():
    out = {}
    for size in (1024, 2048):
        theta, m = spectrum(size)
        out[str(size)] = {str(T): split(theta, m, T + 1) for T in d.WAITS}
        del theta, m
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    obj = data()
    if args.verify:
        d.check(obj, json.loads((HERE / "ceilings.json").read_text()))
        print("Verified the finite upper bounds for all final linear records.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
