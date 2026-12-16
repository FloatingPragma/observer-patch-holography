"""Finite projected current, angular calibration and one fixed set of directions."""

from itertools import product
import json
from math import sqrt
from pathlib import Path
import numpy as np

from . import screen_return as s

OUT = Path(__file__).with_suffix(".json")
N = 12
J = 12
RADII = (3, 4, 6, 12)


def projections(m):
    return m * ((2 * np.arange(J) + 1) / J - 1)


def axes():
    d = 1 / sqrt(2)
    seed = [(1 - d) / 2, 0.5, (1 + d) / 2]
    return np.array(
        [
            np.roll(seed, i) * sign
            for i in range(3)
            for sign in product((-1, 1), repeat=3)
        ]
    )


def bins(u, w, causal=False):
    """Return time in sweeps and weight in units of N/(8π)."""
    out = {}
    for x in u:
        for k, v in enumerate(w):
            for sign in (1,) if causal else (-1, 1):
                key = round(float(x + sign * k), 10)
                out[key] = out.get(key, 0) + 2 * sign * v.imag / len(u)
    return [[k, float(f)] for k, f in sorted(out.items()) if abs(f) > 1e-12]


def forwarded(points):
    selected = np.array([(t, -y) for t, y in points if t > 0])
    t, w = selected.T
    return dict(
        weight=float(sum(w)),
        centre=float(t @ w / sum(w)),
        variance=float((t * t) @ w / sum(w) - (t @ w / sum(w)) ** 2),
    )


def moment(points):
    t, w = np.array(points).T
    return float((t**3 @ w) / (t @ w))


def result():
    h = 2 * max(RADII) + 2
    raw = s.apparatus(h)
    w = s.ordered(raw)
    rays = axes()
    frame = {}
    for m in RADII:
        u = projections(m)
        cluster = bins(u, w)
        frame[str(m)] = dict(
            pulses=cluster,
            future=forwarded(cluster),
            cubic=moment(cluster),
            local_only=bins(u, w, True),
        )
    triad = []
    for direction in np.eye(3):
        v = bins(2 * rays @ direction, w)
        triad.append(dict(pulses=v, future=forwarded(v), cubic=moment(v)))
    diag = bins(2 * rays @ np.array([1, 1, 0]) / sqrt(2), w)
    return dict(
        N=N,
        J=J,
        lags=h,
        axial=frame,
        triad=triad,
        bisector=diag,
        bisector_cubic=moment(diag),
        marked=bins(projections(max(RADII)), s.ordered(s.forget(raw))),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
