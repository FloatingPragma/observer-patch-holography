"""Surface-only preparation of 21 reciprocal and reversal scans.

No depth or 3D flight length is used in the planar integrals. At X
and Y the two signed channel gains have a different spectral shape.
"""

import json
from functools import partial
from itertools import permutations
from math import sqrt

import numpy as np
from scipy.special import j0, roots_legendre

from . import seam_flight_audit as audit

# Face displacements along two triangular axes. One coarse edge is 13/4.
# Each entry also sets a Wick filter and a local zero in 128ths.
CONFIG = {
    "L": (0, 0, 0, 0),
    "R": (1, 0, 0, 3),
    "S": (0, 1, 0, -4),
    "X": (1, 1, 0.5, 2),
    "Y": (1, -1, -0.875, -3),
}
MARKS = np.arange(19, 62)
DIGITS = 10**10


def read_marks(marks, e, mix, gain, shift):
    readings = 2 * gain * np.sin((marks - shift)[:, None] * e) @ mix
    return np.rint(readings * DIGITS).astype(int).tolist()


def make(protocol=None):
    e, w = roots_legendre(1344)
    mu, v = roots_legendre(512)
    e = (1 + e) * 64
    q = e[:, None] * ((1 + mu) / 2)
    p = e[:, None] * np.sqrt(1 - ((1 + mu) / 2) ** 2)
    radial = 64 * w * e * np.sinc(e / (16 * np.pi)) ** 12
    memo = {}
    scans = {}
    for j, (i, k) in enumerate([*permutations(CONFIG, 2), ("X", "Y")]):
        x, y, a, origin = CONFIG[i]
        s, t, b, stop = CONFIG[k]
        flip = j == 20
        if flip:
            b = -b
        du, dv = x - s, y - t
        r = du * du + dv * dv + du * dv
        if r not in memo:
            memo[r] = j0((13 / 4) * sqrt(r) * p) * v / 2
        both = np.cos(a * q) * np.cos(b * q) + np.sin(a * q) * np.sin(b * q)
        mix = radial * np.sum(memo[r] * both, axis=1)
        gain = (8 + j % 7) / 16
        key = i + k + ("flip" if flip else "")
        if protocol is None:
            scans[key] = read_marks(MARKS / 8, e, mix, gain, (stop - origin) / 128)
        else:
            meter = partial(
                read_marks, e=e, mix=mix, gain=gain, shift=(stop - origin) / 128
            )
            scans[key] = protocol(key, meter)
    return {"digits": DIGITS, "marks_eighths": MARKS.tolist(), "scans": scans}


def audit_source(data):
    """Compare the signed arithmetic independently with the exact polynomial."""
    Q = audit.Q
    worst = Q(0)
    gap = Q(10)
    for j, (pair, obs) in enumerate(data["scans"].items()):
        x, y, a, origin = CONFIG[pair[0]]
        s, t, b, stop = CONFIG[pair[1]]
        if pair.endswith("flip"):
            b = -b
        u, v = x - s, y - t
        r2 = Q(169, 16) * (u * u + v * v + u * v) + Q(a - b) ** 2
        times = [Q(mark, 8) - Q(stop - origin, 128) for mark in data["marks_eighths"]]
        assert (times[0] + 6 * audit.H) ** 2 < r2 < (times[-1] - 6 * audit.H) ** 2
        gap = min(gap, times[0] - abs(Q(a)) - abs(Q(b)) - 6 * audit.H)
        gain = Q(8 + j % 7, 16)
        for t, n in zip(times, obs, strict=True):
            for x in audit.profile(t, r2):
                worst = max(worst, abs(gain * x - Q(n, data["digits"])))
    assert gap >= Q(27, 128)
    return float(worst)


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
