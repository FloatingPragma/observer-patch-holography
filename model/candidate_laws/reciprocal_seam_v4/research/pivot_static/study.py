"""Compare an odd release and the opposite sign under one static generator."""

import argparse
import json
from math import factorial, pi, sqrt
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ..pivot.winding import RING, ARM, oriented, stations
from ..work.source_check import PINS, RELEASE, SEED, sphere

READS = (0, 1, 2, 4, 8, 16, 32, 64)
RADIUS = 384
G = pi / 4
INITIAL = 2 * G + 1 / 24
OUT = Path(__file__).with_name("result.json")


def tail(radius, last):
    """Norm error from dropping sites beyond radius, with pi < 22/7."""
    x = Fraction(11 * last, 7)
    assert x < radius + 2
    return 2 * x ** (radius + 1) / factorial(radius + 1) / (1 - x / (radius + 2))


def evolve(radius=RADIUS, times=READS):
    """Evolve both invariant parities of j + side. Keep the diagonal at the cuts."""
    j = np.arange(-radius, radius + 1)
    v = np.zeros((len(times), len(j), 2), complex)
    field = np.zeros((len(j), 2))
    for parity in (0, 1):
        for row, k in enumerate(j):
            side = (int(k) + parity) % 2
            f = oriented(int(k), side)[2]
            field[row, parity] = sum(x * x for x in f) / 108
        eigen, q = eigh_tridiagonal(2 * G + field[:, parity], np.full(2 * radius, -G))
        v[:, :, parity] = (np.exp(-1j * np.outer(times, eigen)) * q[radius]) @ q.T
    return j, field, v / sqrt(2)


def read(j, field, pair, sign):
    # Axis 1 records the launch side. Odd projection is invariant to swapping sides.
    v = pair * [sign, 1]
    p = abs(v) ** 2
    assert abs(p.sum() - 1) < 1e-11
    odd = abs(v[:, 0] - v[:, 1]) ** 2 / 2
    electric = (p * field).sum()
    exchange = G * (np.sum(abs(np.diff(v, axis=0)) ** 2) + p[[0, -1]].sum())
    assert abs(electric + exchange - INITIAL) < 1e-10
    return {
        "odd": float(odd.sum()),
        "antipode_odd": float(odd[j % 6 == 3].sum()),
        "antipode": float(p[j % 6 == 3].sum()),
        "exchange": float(exchange),
        "electric": float(electric),
        "work": float(6 * electric),
    }


def report(mounted=False):
    stations(sphere(1, mounted)[0])
    j, field, pairs = evolve()
    rows = []
    for t, pair in zip(READS, pairs):
        odd = read(j, field, pair, -1)
        control = read(j, field, pair, 1)
        assert abs(odd["odd"] + control["odd"] - 1) < 1e-11
        assert (
            abs(odd["antipode_odd"] + control["antipode_odd"] - odd["antipode"]) < 1e-11
        )
        assert all(odd[k] == control[k] for k in odd if "odd" not in k)
        row = {
            **odd,
            "control_odd": control["odd"],
            "control_antipode_odd": control["antipode_odd"],
        }
        rows.append(dict(intervals=t, **{k: round(x, 10) for k, x in row.items()}))
    return dict(
        release=RELEASE,
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        ring=list(RING),
        held=list(ARM),
        radius=RADIUS,
        norm_cut_bound=float(tail(RADIUS, max(READS))),
        initial_energy=INITIAL,
        work_bound=6 * INITIAL,
        readings=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = report(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2))
