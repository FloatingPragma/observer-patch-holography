"""Compact triangular-lattice sign means at two disjoint sets of local stars.

This generator integrates the regular lattice before the spacing limit.
The source is a calibrated superposition of two vacuum transitions. The
overlapping temporal filters are compared by interference on separate arms.
"""

import json
from functools import cache
from itertools import product

import numpy as np
from scipy.fft import dct
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from . import seam_window as win
from . import seam_words as words
from .registration import HERE, digest

RATE = 128
SPAN = 16
N = RATE * SPAN
DIGITS = 10**9
LAGS = [0, 32, 64, 128]
ROOTS = [(0, 0), (12, 0), (0, 12)]
# Three positions, five initial normal offsets and five normal velocities.
PARAMS = [
    (xy, complex(i, j) / 4) for xy, i, j in product(ROOTS, range(-2, 3), range(-2, 3))
]
np.random.default_rng(2026121613).shuffle(PARAMS)
# Reader can use common beacon names and the first signed orientation pilot.
BEACONS = [(0, 0), (24, 0), (0, 24)]


def orbit(pair):
    x, y = pair
    row = []
    for _ in range(6):
        row.append((x, y))
        x, y = -y, x + y
    return row


def array(home):
    return [
        xy
        for r in win.rings(home, True)[1]
        for xy in orbit((r, 0 if home == "L" else r))
    ]


def canonical(i, j):
    row = orbit((i, j))
    return max(row + [(b, a) for a, b in row])


def filters():
    s = np.array(win.WIDTHS, float)
    t = np.arange(N + 1)[:, None] / RATE
    g = s / np.pi / (t**2 + s**2)
    v = (g - g[-1]) / RATE
    v -= (1 - t / SPAN) / N * (2 * v.sum(axis=0) - v[0])
    # w has compact support, with 2w[j]-w[j-1]-w[j+1]=v[j].
    # This is the actual weight of the six-neighbour sum divided by nine.
    v *= np.sqrt(2 * s)
    assert abs(2 * v.sum(axis=0) - v[0]).max() < 1e-12
    full = np.concatenate([v[:0:-1], v])
    w = -np.cumsum(np.cumsum(full, axis=0), axis=0)
    assert abs(w[-2:]).max() < 1e-8
    w = np.concatenate([np.zeros((1, 4)), w[:-1]])
    assert (
        abs(2 * w - np.roll(w, 1, axis=0) - np.roll(w, -1, axis=0) - full).max() < 1e-8
    )
    return v


@cache
def quadrature(order):
    # Split the primitive reciprocal square into four triangles.
    # Coordinates (b,c)=(r,r*u) in one triangle. Symmetry gives
    # (c,b),(-b,-c),(-c,-b) with the same dispersion and vacuum.
    x, wr = roots_legendre(order * N)
    u, wu = roots_legendre(36 + 12 * order)
    b = (x[:, None] + 1) * np.pi / 2
    c = b * u
    m = 4 * (np.sin(0.5 * b) ** 2 + np.sin(0.5 * c) ** 2 + np.sin(0.5 * (b - c)) ** 2)
    theta = 2 * np.arcsin(np.sqrt(m) / 6)
    measure = wr[:, None] * wu * b * RATE / (4 * np.sqrt(3) * np.sqrt(m * (1 - m / 36)))
    # Distinct radial and angular refinements and cosine oversampling.
    band = dct(filters(), type=1, n=N * (64 * order) + 1, axis=0)
    a = CubicSpline(np.linspace(0, np.pi, len(band)), band, axis=0)(theta)
    norm = 4 * np.einsum("ij,ijk->k", measure, a * a)
    base = measure[:, :, None] * a * a[:, :, 1:2]
    table = np.concatenate(
        [base * np.exp(-1j * t * theta)[:, :, None] for t in LAGS], axis=2
    )
    return b, c, table.reshape(-1, 16), norm


@cache
def matrix(point, order):
    i, j = point
    b, c, table, _ = quadrature(order)
    phase = 2 * (np.cos(b * i + c * j) + np.cos(b * j + c * i))
    return (phase.ravel() @ table).reshape(4, 4)


def digits(z):
    a = np.asarray(z)
    assert abs(a).max() < 1.0000001
    return np.rint(np.stack([a.real, a.imag], axis=-1) * DIGITS).astype(int).tolist()


def source(xy, w, home, order):
    z = np.array(
        [matrix(canonical(i - xy[0], j - xy[1]), order) for i, j in array(home)]
    )
    z = z / np.sqrt(quadrature(order)[3][1])
    return words.source_means(z, w)


def generate(order):
    norm = quadrature(order)[3]
    blank = matrix((0, 0), order)[0].real
    assert abs(blank[1] - norm[1]) < 1e-11
    # Weyl word phase is removed by its own vacuum pilot. Use a
    # separate arbitrary phase origin at each home after that control.
    homes = {}
    for h, phase in [("L", 1), ("R", 1j)]:
        pts = array(h)
        pilots = []
        panel = pts + BEACONS
        for x, y in panel:
            pilots.append(
                [
                    np.exp(matrix(canonical(i - x, j - y), order)[0, 1].real - norm[1])
                    for i, j in panel
                ]
            )
        field = phase * np.exp(-np.array([1.0, 2.0])[:, None] * norm)
        # Cross width and delayed calibration by the compensated word.
        echo = np.exp(blank - (norm[1] + norm) / 2)
        wait = matrix((0, 0), order)[1:, 1]
        clock = np.exp(wait - norm[1])
        cases = []
        for xy, w in PARAMS:
            values = source(xy, w, h, order)
            cases.append(digits(words.GAIN * values * field))
        signed = field[:, 1] * source((0, 0), 0.5j, h, order)[0, 0, :, 1]
        homes[h] = {
            "blank": digits(field),
            "echo": digits(echo),
            "ranges": digits(pilots),
            "orientation": digits(words.GAIN * signed),
            "clock": digits(clock),
            "marks": [(7 if h == "L" else 31) * RATE + n for n in LAGS],
            "cases": cases,
        }
    return homes


def make():
    return {
        "law": "Regular planar face lattice, finite electric difference filters",
        "scope": "Calculated interference means of overlapping words. No direct position measurements.",
        "word_plan": digest(HERE / "seam_words.json"),
        "signed_digits": DIGITS * words.GAIN,
        "scale": words.GAIN,
        "apparatus": digest(HERE / "seam_window.json"),
        "marks_per_unit": RATE,
        "span": SPAN,
        "digits": DIGITS,
        "homes": generate(2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
