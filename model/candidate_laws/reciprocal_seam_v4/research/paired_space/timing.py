"""Ideal two-arm timing control. No native event times enter this file."""

import json
import math
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations

import numpy as np

UNIT = 4096
# Each tuple is a common longitudinal setting and two transverse settings.
STATIONS = ((0, 0, 0), (4, 0, 0), (0, 4, 4), (0, 4, -4), (2, -4, 0), (6, 0, 4))
FRAMES = ((0, 1, 2, 3), (4, 1, 3, 2))


def rays():
    # Start at s=0 with w_A=w_B=-2, y_A=-1 and y_B=-3.
    # Change s by four, k_A/q_A=0, k_B/q_B=1. Each record
    # follows its own planar ray. The combined address is the output.
    for s in (0, 4, 8):
        wa, wb = -2, -2 + s
        mean = (wa + wb) // 2
        yield ((s + mean) // 2, (s - mean) // 2, -1, -3 + s)


def can_report(a, b, delay):
    x, u, v = [j - i for i, j in zip(a, b, strict=True)]
    h = delay + x
    if h < 0:
        return False
    if h == 0:
        return u == v == 0 and delay >= x
    # Independently determine the earliest w increment on each arm.
    # Can both be paid for by the available sum of the w increments?
    first = F(u * u, h)
    second = F(v * v, h)
    return first + second <= 2 * (delay - x)


def onset(a, b):
    if a == b:
        return 0
    lo, hi = 0, UNIT
    while not can_report(a, b, F(hi, UNIT)):
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if can_report(a, b, F(mid, UNIT)):
            hi = mid
        else:
            lo = mid
    return hi


@dataclass(frozen=True)
class Bound:
    """Closed rational intervals. The inverse is used only on positive determinants."""

    lo: F
    hi: F

    def __add__(self, other):
        return Bound(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bound(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        z = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Bound(min(z), max(z))

    def scale(self, n):
        return self * Bound(F(n), F(n))

    def inverse(self):
        if self.lo <= 0:
            raise ValueError("No certified positive pivot")
        return Bound(1 / self.hi, 1 / self.lo)

    def display(self):
        return [math.floor(self.lo * 1e6) / 1e6, math.ceil(self.hi * 1e6) / 1e6]


def squares(returns):
    # Work from the observed successive delay bins alone.
    return [
        [Bound(F(max(n - 1, 0), UNIT) ** 2, F(n, UNIT) ** 2) for n in row]
        for row in returns
    ]


def dot(u, v):
    return sum((x * y for x, y in zip(u, v, strict=True)), start=Bound(F(0), F(0)))


def forecast(d, frame):
    base, *axes = frame

    def inner(i, j):
        return (d[base][i] + d[base][j] - d[i][j]).scale(F(1, 2))

    def vector(i):
        return [inner(i, j) for j in axes]

    g = [vector(i) for i in axes]

    def cofactor(i, j):
        a, b = (i + 1) % 3, (i + 2) % 3
        c, e = (j + 1) % 3, (j + 2) % 3
        return g[a][c] * g[b][e] - g[a][e] * g[b][c]

    adj = [[cofactor(j, i) for j in range(3)] for i in range(3)]
    det = dot(g[0], adj[0])
    assert g[0][0].lo > 0 and adj[2][2].lo > 0 and det.lo > 0
    inv = det.inverse()

    def product(u, v):
        return dot(u, [dot(row, v) for row in adj]) * inv

    def minus(u, v):
        return [x - y for x, y in zip(u, v, strict=True)]

    # Rows 6 and 7 contain the two first packet sightings. Row 8 is sealed.
    pos = vector(6)
    step = minus(vector(7), pos)
    target = minus(vector(5), pos)
    residual = minus(target, [x.scale(2) for x in step])
    return {
        "frame": frame,
        "determinant": det.display(),
        "speed_squared": product(step, step).scale(F(1, 9)).display(),
        "forecast_squared": product(residual, residual).display(),
        "step_dot_final_sightline": product(step, residual).display(),
    }


def reconstruct(d, frame):
    # A representative reconstruction from bin midpoints with Cholesky axes.
    b, *axes = frame
    sq = np.array(
        [
            [float((u.lo + u.hi) / 2) if u is not None else np.nan for u in row]
            for row in d
        ]
    )
    g = (sq[b, :, None] + sq[b, None, :] - sq) / 2
    u = np.linalg.cholesky(g[np.ix_(axes, axes)])
    return np.linalg.solve(u, g[axes, :8]).T


def report():
    track = list(rays())
    stamps = [t for t, *_ in track]
    addresses = [*STATIONS, *(tuple(a) for _, *a in track)]
    counts = [[onset(a, b) for b in addresses] for a in addresses]
    assert all(counts[i][j] == counts[j][i] for i, j in combinations(range(9), 2))
    d = squares(counts)
    # Seal every range of the final event, both earlier ranges to the
    # test station and the inter-event ranges before passing the records.
    obs = [row[:8] for row in d[:8]]
    for i, j in [(5, 6), (5, 7), (6, 7)]:
        obs[i][j] = obs[j][i] = None
    fits = [forecast(obs, f) for f in FRAMES]
    a, b = [reconstruct(obs, f) for f in FRAMES]
    aa = a[1:4] - a[0]
    bb = b[1:4] - b[0]
    left, _, right = np.linalg.svd(aa.T @ bb)
    rotation = left @ right
    moved = (a - a[0]) @ rotation + b[0]
    dt = stamps[1] - stamps[0]
    error = (moved[7] - moved[6] - b[7] + b[6]) / dt
    return {
        "type": "Synthetic planar signal cones. Both transverse readings are retained.",
        "units_per_time": UNIT,
        "clock": stamps,
        "onsets": counts,
        "bounds": fits,
        "sealed_squared_range": d[5][8].display(),
        "first_frame_estimates": a.tolist(),
        "second_frame_estimates": b.tolist(),
        "common_velocity_error": float(np.linalg.norm(error)),
        "common_sighting_error": float(np.linalg.norm((moved - b)[6:], axis=1).max()),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
