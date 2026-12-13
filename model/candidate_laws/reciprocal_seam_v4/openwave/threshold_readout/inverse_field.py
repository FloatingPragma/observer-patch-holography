"""Inverse response from all eight staggered electric cuts, plus two pulse trains."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import numpy as np

from . import nine_scale as source

s = source.s
UNIT = s.UNIT
SLOPE_ERR = Q(1, 40000)
RATIO_UNIT = 10**6
EPS = 1e-5
EDGES = ((0, 2), (1, 3), (0, 3), (1, 2))


def align(raw):
    """B[n,i,j] is the measured slope at local label lag n+2."""
    entries = {}
    for start, block in enumerate(raw):
        for elapsed, frame in enumerate(block, 1):
            n = source.clock(start + elapsed)[:, None] - source.clock(start) - 2
            for i, j in np.argwhere((n >= 0) & (n < 10)):
                key = int(n[i, j]), min(i, j), max(i, j)
                val = frame[i][j]
                assert entries.setdefault(key, val) == val
    b = np.zeros((10, 8, 8), dtype=int)
    for n, i, j in np.ndindex(b.shape):
        if (i + j + n) % 2 == 0:
            b[n, i, j] = entries[n, min(i, j), max(i, j)]
            if abs(i - j) > n:
                assert b[n, i, j] == 0
    return b


def inverse(a):
    """Small exact matrices over the rationals."""
    n = len(a)
    z = np.column_stack((a, np.eye(n, dtype=int)))
    for i in range(n):
        assert z[i, i]
        z[i] *= 1 / z[i, i]
        for j in range(n):
            if i != j:
                z[j] -= z[j, i] * z[i]
    return z[:, n:]


def enclosure(b, x):
    """Row/column delays shifted so each full sweep is one power of x."""
    g = np.empty((8, 8), dtype=object)
    e = np.empty_like(g)
    for i, j in np.ndindex(g.shape):
        samples = b[abs(i - j) :: 2, i, j].tolist()
        factor = x ** max(0, i - j)
        g[i, j] = factor * sum(Q(v, UNIT) * x**k for k, v in enumerate(samples))
        e[i, j] = (
            abs(factor) * (SLOPE_ERR + Q(81, 2) * abs(x) ** len(samples)) / (1 - abs(x))
        )
    v = inverse(g)
    h = abs(v) @ e
    assert max(h.sum(1)) < Q(1, 5)
    err = inverse(np.eye(8, dtype=int) - h) @ h @ abs(v)
    bounds = []
    for offset in (0, 2):
        ix = tuple((offset + i, offset + j) for i, j in EDGES)
        assert [v[p] > 0 for p in ix] == [True, True, False, False]
        lo = [abs(v[p]) - err[p] for p in ix]
        hi = [abs(v[p]) + err[p] for p in ix]
        assert min(lo) > 0
        bounds.append(
            [
                floor(RATIO_UNIT * lo[0] * lo[1] / hi[2] / hi[3]),
                ceil(RATIO_UNIT * hi[0] * hi[1] / lo[2] / lo[3]),
            ]
        )
    return bounds


def vertices(b, last):
    b = b / UNIT
    v = [np.linalg.inv(b[0])]
    for n in range(1, last + 1):
        v.append(-v[0] @ sum(b[m] @ v[n - m] for m in range(1, n + 1)))
    return np.array(v)


def train(b):
    # The fixed-ratio control uses no coefficients beyond lag index four.
    v = vertices(b, 4)
    drive = np.zeros((6, 8, 2))
    drive[:5] = v[:, :, 3, None]
    alt = v[3, 0, 3] * (
        v[4, 0, 2] / v[2, 0, 2] + v[4, 1, 3] / v[2, 1, 3] - v[3, 1, 2] / v[1, 1, 2]
    )
    drive[5, 0] = (alt, vertices(b, 5)[5, 0, 3])
    return np.rint(drive * UNIT).astype(int)


def native(companion, pulses):
    """Propagate opposite pulse signs. No in-flight measurements."""
    guide = s.Guide()
    keep = np.repeat(guide.data[0][:, 9] == companion, 5)
    cuts = np.repeat(guide.data[-1][:, :8], 5, axis=0)[keep]
    gates = [guide.layer(layer)[keep][:, keep] for layer in source.m.LAYERS]
    x = np.tile(source.m.bank(companion)[0][keep, None], (1, 4))
    stop = 15
    for count in range(stop):
        phase = np.zeros((len(x), 2))
        for j, tick in enumerate(source.clock(count)):
            if 0 <= tick <= 5 and source.clock(count - 1)[j] < tick:
                phase += cuts[:, j, None] * (pulses[tick, j] / UNIT)
        x *= np.exp(1j * EPS * np.column_stack((phase, -phase)))
        x = gates[count % 4] @ x
    assert source.clock(stop)[0] == 7
    reports = cuts[:, 0] @ (abs(x) ** 2)
    return np.rint(1e12 * reports.reshape(2, 2).T).astype(int).tolist()


def read(mounted=False):
    raw = Path(source.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    chart = s.wiring(mounted)
    assert all(data[k] == val for k, val in chart.items())
    assert data["unit"] == UNIT
    d = dict(
        **chart,
        nine_scale_sha256=sha256(raw).hexdigest(),
        pulse_unit=UNIT,
        ratio_unit=RATIO_UNIT,
        mean_unit=10**12,
    )
    for label, companion in (("N", 4), ("P", 5)):
        b = align(data[label]["response"])
        pulses = train(b)
        d[label] = dict(
            constant=enclosure(b, Q(1, 25)),
            alternating=enclosure(b, Q(-1, 25)),
            common=pulses[:5, :, 0].tolist(),
            final=pulses[5, 0].tolist(),
            means=native(companion, pulses),
        )
    return d


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
