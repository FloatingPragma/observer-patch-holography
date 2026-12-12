"""Independent grounded projection and a sensitivity check on endpoint sharing."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"


def frame(graph):
    """Ground at owner 0, keep integer numerators of the exact potential map."""
    edge = np.array(graph, dtype=int)
    u, v = edge.T
    d = np.eye(80, dtype=int)[:, u] - np.eye(80, dtype=int)[:, v]
    assert d.shape == (80, 105)
    lap = d @ d.T
    inv = sp.Matrix(lap[1:, 1:].tolist()).inv(method="DM")
    den = int(sp.ilcm(*(a.q for a in inv)))
    k = np.zeros((80, 80), dtype=object)
    k[1:, 1:] = np.array(
        [[int(a * den) for a in row] for row in inv.tolist()], dtype=object
    )
    assert np.array_equal((lap @ k)[1:, 1:], den * np.eye(79, dtype=object))
    return d, k @ d, den, u, v


def words(layout, sector):
    # Rank for sharing: upper 0, colour 1, vacancy 2, lower 3.
    w = np.full((81, 80), 2, dtype=int)
    for t, (a, b, c, minority) in enumerate(product(range(3), repeat=4)):
        w[t, layout[:-1]] = 1
        w[t, layout[-1]] = -3 * sector
        for group, slot in enumerate((a, b, c)):
            lower = (group == minority) if sector else (group != minority)
            w[t, layout[3 * group + slot]] = -3 * int(lower)
    assert len(np.unique(w, axis=0)) == 81
    return w


def priority(w, d, u, v):
    neighbours = abs(d) @ abs(d.T)
    np.fill_diagonal(neighbours, 0)
    star = (w == -3) & ((w == 1).astype(int) @ neighbours == 3)
    bias = np.sign(abs(w[:, v]) - abs(w[:, u]))
    bias[star[:, u] | star[:, v]] = 0
    return bias


def verify_calibrations(meter):
    d, m, den, u, v = meter
    for station in (7, 9):
        adjacent = np.flatnonzero(d @ d[station] == -1)
        assert len(adjacent) == 3
        for fill in (True, False):
            w = np.full((1, 80), 2, dtype=int)
            w[0, station] = 0
            if fill:
                w[0, station] = -3
                w[0, adjacent] = 1
            g = np.where(w == 2, 0, w) @ m
            assert not (priority(w, d, u, v) * g).any()
            assert int((g * g).sum()) == (3 if fill else 0) * den**2
            assert int(((g * g) @ abs(d[station]))[0]) == (3 if fill else 0) * den**2


def bounds(g, weight, r, meter):
    d, m, den, _, _ = meter
    w = g * weight
    c = w * den - (w @ d.T) @ m
    assert not (c @ d.T).any() and not (c * (w * den - c)).sum()
    a = Fraction(int((g * w).sum()), len(g) * 36 * den**2)
    variance = Fraction(int((c * c).sum()), len(g) * 72 * den**4)
    # Upper round the square root, independently on a 10^-14 grid.
    sq = r * variance * 10**28
    n = isqrt(sq.numerator // sq.denominator) + 1
    assert (n - 1) ** 2 <= sq < n**2
    e = Fraction(2 * n, 10**14)
    return a - e, a + e + r


def run():
    deps = {}

    def load(p):
        b = p.read_bytes()
        deps[str(p.relative_to(HERE.parents[1]))] = sha256(b).hexdigest()
        data = json.loads(b)
        assert data["release"] == RELEASE and data["level1_manifest_sha256"] == MANIFEST
        return data

    graph = load(HERE.parent / "partner_profile/readings.json")["surveys"]["level1"]
    releases = load(HERE.parents[1] / "row_13/uniform_release/readings.json")
    meter = frame(graph)
    verify_calibrations(meter)
    d, m, den, u, v = meter
    results = {}
    for row in releases["outcomes"]:
        layout, sector = row["layout"], row["charge"]
        name = ("P" if sector else "N") + str(layout[-1])
        w = words(layout, sector)
        q = np.where(w == 2, 0, w)
        g = q @ m
        assert np.array_equal(g @ d.T, den * q.astype(object))
        base = Fraction(int((g * g).sum()), 81 * 18 * den**2)
        assert base == Fraction(row["minimum_gradient"])
        r = Fraction(row["released_work"]) - base
        assert 0 <= r <= Fraction(row["uniform_residual_upper"]) ** 2 / 18
        bias = priority(w, d, u, v)
        if name == "P9":
            selected = [1, 1, 0, 1, 0, 1, 1, 1, -3, -3]
            arm = w[:, layout].tolist().index(selected)
            station = layout[-1]
            own = (1 + bias[arm]) * (u == station) + (1 - bias[arm]) * (v == station)
            assert not own.any()
            neighbours = np.flatnonzero(d @ d[station] == -1)
            assert neighbours.tolist() == [6, 11, 37]
            assert w[arm, neighbours].tolist() == [1, 0, 1]
            ceiling = Fraction(row["uniform_residual_upper"]) ** 2 / 18
            assert ceiling < Fraction(".000000157")
            local = dict(
                station=station,
                charges=selected,
                equal_floor=Fraction(1, 12),
                priority_ceiling=ceiling,
            )
        a = np.isin(u, layout[:-1]).astype(int)
        b = np.isin(v, layout[:-1]).astype(int)
        weight = (1 + bias) * a + (1 - bias) * b
        assert weight.min() >= 0 and weight.max() <= 2
        results[name] = {
            "equal": bounds(g, a + b, r, meter),
            "priority": bounds(g, weight, r, meter),
        }
    assert set(results) == {"N7", "N9", "P7", "P9"}
    gaps = {}
    for channel in ("equal", "priority"):
        x, y = results["N7"][channel], results["P9"][channel]
        gaps[channel] = x[0] - y[1], x[1] - y[0]
    assert gaps["equal"][0] > Fraction(".08380786")
    assert gaps["priority"][1] < Fraction("-.00079721")
    return dict(
        manifest_sha256=MANIFEST,
        inputs=deps,
        apertures=results,
        N7_minus_P9=gaps,
        outside=local,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), default=str, indent=2))
