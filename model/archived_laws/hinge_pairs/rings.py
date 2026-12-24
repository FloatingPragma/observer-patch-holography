"""Only remote contrasts and their raw return calibration enter the pulse reader."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, isqrt

import numpy as np

from ..hinge_corners.read import decode

AXES = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def station(inputs, replies):
    """Align the receiver's three corners and the reports of its neighbours."""
    aligned = np.sign(replies[0]) * replies
    # Some stations have three equal inputs on the very first delivery.
    dx = inputs[:3] - inputs[:3, :, :1]
    dy = aligned[1:4] - aligned[1:4, :, :1]
    if not dx.any():
        raise ValueError("No differential return")
    key = next(zip(*np.nonzero(dx)))
    gain, extra = divmod(-dy[key], dx[key])
    if extra or gain <= 0 or np.any(dy + gain * dx):
        raise ValueError("Inconsistent gain")
    copies = aligned[4:15:2] + gain * inputs[3:14:2]
    return int(gain), decode(copies[:, None], 2 * gain)[:, 0]


def contrast(probe, reference):
    g, p = station(*probe)
    k, r = station(*reference)
    if g != k:
        raise ValueError("Unmatched station calibration")
    v = p - r
    total = v.sum(axis=1, keepdims=True)
    return g, (total, 3 * v - total)


def normalized(v, gain, radius):
    """Divide by first nonzero vector, checking every component and all cuts."""
    if not v.any():
        return None
    j = 2 * radius - 2
    if v[:j].any() or not v[j].any():
        raise ValueError("Wrong front")
    i = np.flatnonzero(v[j])[0]
    ratios = []
    for n, z in enumerate(v[j:]):
        if np.any(z * v[j, i] != v[j] * z[i]):
            raise ValueError("Change of polarization")
        ratios.append(Q(int(z[i]), int(v[j, i]) * gain ** (2 * n)))
    return tuple(ratios)


def infer(ratios, radius):
    """Use exactly three ratios including the leading one."""
    one, p, q = ratios
    if one != 1 or radius not in (1, 2):
        raise ValueError("Wrong station fit")
    if radius == 1:
        a = p / 6
        square = (q - 24 * a * a + 4) / 40
    else:
        a = p / 10
        square = (q - 60 * a * a + 6) / 48
    if square <= 0:
        raise ValueError("Missing propagation")
    b = Q(isqrt(square.numerator), isqrt(square.denominator))
    if b * b != square or abs(a) + 3 * b > 1:
        raise ValueError("Incompatible spatial bands")
    return a, b


def vote(values):
    """Strict majority on one, two or three complete rings of reports."""
    if len(values) not in (6, 12, 18):
        raise ValueError("Incomplete station set")
    value, n = Counter(values).most_common(1)[0]
    if 2 * n <= len(values):
        raise ValueError("No majority")
    return value


@lru_cache(None)
def shifts(k, x, y):
    # Entry of (6I - T)^k between the source and station (x,y).
    if not k:
        return int((x, y) == (0, 0))
    return 6 * shifts(k - 1, x, y) - sum(shifts(k - 1, x + i, y + j) for i, j in AXES)


@lru_cache(None)
def predict(a, b, radius):
    previous, now = [], [1]
    values = []
    for n in range(8):
        if n >= 2 * radius:
            z = 0
            for i, c in enumerate(now):
                for k in range(i // 2 + 1):
                    z += (
                        c
                        * comb(i, 2 * k)
                        * a ** (i - 2 * k)
                        * b ** (2 * k)
                        * shifts(k, radius, 0)
                    )
            values.append(z)
        nxt = [0] + [(2 if n else 1) * c for c in now]
        for j, c in enumerate(previous):
            nxt[j] -= c
        previous, now = now, nxt
    return tuple(x / values[0] for x in values)


def read(rings):
    """Fit disjoint station sets, then withhold all later comparisons."""
    result = []
    if len(rings) != 3 or any(len(ring) != 6 for ring in rings):
        raise ValueError("Incomplete station set")
    first = None
    for i, ring in enumerate(rings, 1):
        normals = [normalized(z, g, i) for g, z in ring]
        if all(z is None for z in normals):
            result.append(None)
            continue
        if i > 1 and first is None:
            raise ValueError("Silent ring")
        if None in normals:
            raise ValueError("Missing signal")
        if i <= 2:
            estimates = [infer(v[:3], i) for v in normals]
            chosen = vote(estimates)
            if set(estimates) != {chosen}:
                raise ValueError("Stations disagree")
            if i == 1:
                first = chosen
            elif chosen != first:
                raise ValueError("Rings disagree")
        expected = predict(*first, i)
        if any(v != expected for v in normals):
            raise ValueError("Different pulse")
        result.append([str(v) for v in normals[0]])
    if all(z is None for z in result):
        return None
    if None in result:
        raise ValueError("Silent ring")
    a, b = first
    return dict(
        a=str(a), b=str(b), cosines=[str(a + 3 * b), str(a - 3 * b)], ratios=result
    )
