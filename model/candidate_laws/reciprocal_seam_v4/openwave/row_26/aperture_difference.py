"""Two spacelike angular averages isolate a timelike return on the signed guide."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import mark_echo
from . import mark_tail as turn
from . import signed_marks as marks

OUT = Path(__file__).with_suffix(".json")
N = 160
FIRST, EMIT, LAST = 30, 40, 80
WIDTH = 1 / 80


def label(n):
    return marks.ORIGIN + n / N


def response_arm(path, idx, shared):
    """Use a fixed early insertion and all post- and pre-insertion readouts."""
    extent = int(max(abs(idx - EMIT))) + max(LAST - EMIT, EMIT - FIRST)
    size, tap = marks.guide.geometry(extent)
    pilot = np.zeros(size)
    pilot[tap : tap + 4] = marks.guide.PILOTS[:, path]
    one = {0: np.zeros((size, 2), complex)}
    one[0][tap : tap + 4] = marks.guide.PILOTS
    for step in (-1, 1):
        for j in range(1, LAST - FIRST + 1):
            one[step * j] = mark_echo.sweep(one[step * (j - 1)], step < 0)

    def vectors(n):
        a = np.stack([one[n - k][:, path] for k in idx])
        pair = a[:, :, None] * pilot
        empty = a @ pilot if shared else np.zeros(len(idx), complex)
        if shared:
            pair = (pair + pair.swapaxes(1, 2)) / sqrt(2)
        diag = np.arange(size)
        pair[:, diag, diag] = 0
        return empty, pair

    all_stops = np.empty((LAST - FIRST + 1, len(idx), len(idx)), complex)
    for direction, end in ((-1, FIRST), (1, LAST)):
        vacuum, pair = vectors(EMIT)
        for stop in range(EMIT, end + direction, direction):
            if stop != EMIT:
                for offset in (0, 1) if direction > 0 else (1, 0):
                    turn.layer(pair, offset, backward=direction < 0)
            v, b = vectors(stop)
            product = b.reshape(len(idx), -1).conj() @ pair.reshape(len(idx), -1).T
            all_stops[stop - FIRST] = product + np.outer(v.conj(), vacuum)
    return all_stops


def response(shared):
    indices, g = marks.shape(WIDTH, N)
    idx = indices[g != 0]
    g = g[g != 0]
    e, d = [response_arm(i, idx, shared) for i in (0, 1)]
    _, rec = marks.trials(WIDTH, N)
    z = rec["blank_chance"]
    lag = np.arange(FIRST, LAST + 1) - EMIT
    raw = marks.blank()[abs(lag)]
    blank = np.where(lag < 0, raw.conj(), raw)
    occupied = pi * (g @ (e * d) @ g)
    return 4 * N * N * label(EMIT) * (occupied - (1 / z - 1) * blank).imag


def shell(last, slopes):
    p, b = label(FIRST - 0.5), label(last + 0.5)
    radius = (b - p) / 2
    mid = (b + p) / 2
    # Every uniform cosine bin projects to one nearest sweep.
    edges = (mid - label(np.arange(FIRST, last + 2) - 0.5)) / radius
    prob = -np.diff(edges) / 2
    return dict(
        mid=mid,
        radius=radius,
        upper=b,
        lower=p,
        margin=radius - (mid - label(EMIT)),
        mean=float(prob @ slopes[: len(prob)]),
    )


def target(a, lo, hi):
    def primitive(s):
        return -8 * a * s / (s - a) ** 2

    return primitive(hi) - primitive(lo)


def contrast(shared):
    slopes = response(shared)
    left, right = [shell(n, slopes) for n in (LAST - 1, LAST)]
    integrated = 2 * (right["radius"] * right["mean"] - left["radius"] * left["mean"])
    return dict(
        colour=2 if shared else 3,
        spherical=[left, right],
        clock_bin=float(slopes[-1] / N),
        difference=integrated,
        slopes=slopes.tolist(),
    )


def report():
    a = label(EMIT)
    lo, hi = label(LAST - 0.5), label(LAST + 0.5)
    total = target(a, lo, hi)
    weight = lo + hi - 2 * label(FIRST - 0.5)
    return dict(
        scope="Fixed directional projection on v4 guides. Angular comparisons are assembled. Canonical geometry is conditional.",
        sweeps=N,
        trigger=a,
        window=[lo, hi],
        prediction_per_mass=total,
        leakage_floor_per_mass=total / weight,
        probes=[contrast(s) for s in (False, True)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
