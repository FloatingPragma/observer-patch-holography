"""Signed angular pulses and a comparison which keeps only elapsed local lags."""

import json
from math import atanh, cosh, log, sinh, tanh
from pathlib import Path

import numpy as np

from ..row_28 import guide_current as guide

OUT = Path(__file__).with_suffix(".json")
RADII = (1, 4, 5, 16, 64)
MAX = 2 * max(RADII) + 2


def traces(tape, weights):
    """Both orders use the same sign frequencies. Only the second cuts local lags."""
    h = 2 * guide.ordered(tape).imag
    q = np.asarray(weights, dtype=float)
    r = len(q) // 2
    if (
        r < 1
        or q.shape != (2 * r + 1,)
        or not np.all(q >= 0)
        or abs(sum(q) - 1) > 1e-12
        or len(h) < 2 * r + 3
    ):
        raise ValueError("Need normalized offsets and a full sign tape")
    t = np.arange(-r - 2, r + 3)
    lag = t[:, None] - np.arange(-r, r + 1)
    g = h[abs(lag)]
    return t, (np.sign(lag) * g) @ q, ((lag > 0) * g) @ q


def sparse(t, y):
    return [
        [int(k), round(float(v), 12)]
        for k, v in zip(t, y, strict=True)
        if abs(v) > 1e-12
    ]


def row(tape, radius):
    q = np.ones(2 * radius + 1) / (2 * radius + 1)
    t, ordered, local = traces(tape, q)
    positive = t > 0
    hit = -ordered[positive]
    return dict(
        radius=radius,
        ordered=sparse(t, ordered),
        positive_area=round(float(sum(hit)), 12),
        positive_centroid=round(float(t[positive] @ hit / sum(hit)), 12),
        local_first=int(t[np.flatnonzero(abs(local) > 1e-12)[0]]),
        local_last=int(t[np.flatnonzero(abs(local) > 1e-12)[-1]]),
        local_at_one=round(float(local[t == 1].item()), 12),
    )


def clock_ranges(radius):
    """Conditional only. Each independently clocked one-way lag may slip half a bin."""
    d = log(2)
    delta = d / (2 * radius + 1)
    sends = [-2 * d, 0, 2 * d]

    def receiver(u):
        return 2 * atanh(tanh(d / 2) * tanh(u / 2)) / sinh(d)

    def limits(clock):
        early = [clock(u + d - delta) for u in sends]
        late = [clock(u + d + delta) for u in sends]
        lo = (early[1] - late[0]) / (late[2] - early[1])
        hi = (late[1] - early[0]) / (early[2] - late[1])
        return [round(lo, 10), round(hi, 10)]

    return dict(
        optical_half_bin=round(delta, 10),
        static_Q=limits(lambda u: u / cosh(d)),
        diamond_Q=limits(receiver),
    )


def report():
    tape = guide.tapes(MAX)
    r = max(RADII)
    q = np.ones(2 * r + 1) / (2 * r + 1)
    for s in (-1, 1):
        q[r + 3 * s] += q[r + 2 * s]
        q[r + 2 * s] = 0
    t, shifted, _ = traces(tape, q)
    return dict(
        maximum_sweeps=MAX,
        holders_per_path=guide.geometry(MAX)[0],
        taps_from_zero=list(range(guide.geometry(MAX)[1], guide.geometry(MAX)[1] + 4)),
        samples=[row(tape, radius) for radius in RADII],
        shifted_coverage_64=sparse(t, shifted),
        hypothetical_two_clock={str(k): clock_ranges(k) for k in RADII},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
