"""One-pair endpoint control on shortened signed launches, including two marks per path."""

from functools import cache
from itertools import combinations, product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import signed_marks as s

N = 160
WIDTH = 1 / 80
H = 8
SIZE, START = s.guide.geometry(H)
OUT = Path(__file__).with_suffix(".json")
WORDS = [
    sum(1 << i for i in row) for k in range(3) for row in combinations(range(SIZE), k)
]
INDEX = {w: i for i, w in enumerate(WORDS)}


@cache
def moves(i):
    x = 1 << i
    left = [w for w in WORDS if w & (3 * x) == x]
    return [INDEX[w] for w in left], [INDEX[w + x] for w in left]


def walk(v, n):
    """Unitary partial swaps with the original restriction on the two-mark collision."""
    out = v.copy()
    a = (1 - 1j * np.sign(n)) / 2
    for _ in range(abs(n)):
        for parity in (0, 1) if n > 0 else (1, 0):
            for i in range(parity, SIZE - 1, 2):
                p, q = moves(i)
                u, w = out[p], out[q]
                out[p], out[q] = a * u + (1 - a) * w, a * w + (1 - a) * u
    return out


@cache
def addresses(i):
    return np.array([INDEX.get(w ^ (1 << i), len(WORDS)) for w in WORDS])


def flip(v, i):
    # The final bra has at most two marks. Dropped triples never re-enter.
    return np.vstack((v, np.zeros((1, v.shape[1]))))[addresses(i)]


@cache
def inputs(stop):
    idx, g = s.shape(WIDTH, N)
    active = g != 0
    idx = idx[active] - int(idx.mean()) + 4
    pair = np.zeros((len(WORDS), 2), complex)
    pair[START + 1 : START + 5] = s.guide.PILOTS
    cols = [walk(pair, stop - int(j)) for j in idx]
    blank = np.zeros_like(pair)
    blank[0] = 1
    block = np.stack([blank, *cols], axis=1)
    return block[:, :, 0], block[:, :, 1], np.r_[0, -1j * sqrt(pi) * g[active]]


def mean(v, pilot):
    return sum(x * flip(v, START + i) for i, x in enumerate(pilot) if x)


def local(v, pilot, lag):
    """Ordered product and two separate local instruments, as forms on the launch columns."""
    full = walk(v, lag)
    direct = walk(mean(v, pilot), lag).conj().T @ mean(full, pilot)
    project, kick = np.zeros((2, len(direct), len(direct)), complex)
    for i, x in enumerate(pilot):
        if not x:
            continue
        moved = walk(flip(v, START + i), lag)
        for sign in (-1, 1):
            # Unnormalized projected result, then independent fair kick sign.
            a = (full + sign * moved) / 2
            b = (full + 1j * sign * moved) / sqrt(2)
            project += x * sign * (a.conj().T @ mean(a, pilot))
            kick += x * sign * (b.conj().T @ mean(b, pilot)) / 2
    return direct, project, kick


def analyze(early, late):
    e, d, w = inputs(early)
    b = np.vdot(w, ((e.conj().T @ e) * (d.conj().T @ d)) @ w).real
    factors = [
        local(v, pilot, late - early)
        for v, pilot in zip((e, d), s.guide.PILOTS.T, strict=True)
    ]
    forms = np.multiply(*factors)
    blank = forms[:, 0, 0].real
    pulse = np.array([np.vdot(w, f @ w).real / b for f in forms])
    launched = (blank + b * pulse) / (1 + b)
    delta = pulse[0] - blank[0]
    slopes = {}
    for k in (1, 16, 4096):
        slope = N**2 * b * delta / (4 * pi * k)
        slopes[str(k)] = dict(
            slope=slope, unit_change=slope / (1 + b / k), bound=4 * N**2 * b / (pi * k)
        )
    return dict(
        stops=[early, late],
        norm=float(b),
        blank=blank.tolist(),
        unit=launched.tolist(),
        collective=slopes,
    )


def report():
    rows = [analyze(i, j) for i, j in product((0, 1), (7, 8))]
    rectangle = sum(
        sgn * (row["unit"][0] / row["blank"][0] - 1) * (1 + row["norm"])
        for sgn, row in zip((1, -1, -1, 1), rows, strict=True)
    )
    return dict(
        scope="Supplied paired paths and local projective and quarter-turn comparisons.",
        size=SIZE,
        first=START,
        sweeps_per_unit=N,
        width=WIDTH,
        columns=["ordered_real", "projections", "kicks"],
        log_rectangle_derivative_times_K=rectangle,
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
