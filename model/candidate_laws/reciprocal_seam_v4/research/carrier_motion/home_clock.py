"""Calibrate the active modular interval on the single-outlet tree class.

Use only diagonal phase ratios and the localized first home return.
The principal branch, common pair rule and reference are assumptions.
"""

from itertools import product
from math import asin, atan, atanh, cos, sqrt, tan

import networkx as nx
import numpy as np
from scipy.optimize import brentq

from .home_return import DEN, EPS

LOCAL = "abcdefghi"


def branches(x, zeta):
    def w(t):
        return asin(sqrt(x / (1 - t * t)))

    def test(t):
        return atan(t * tan(w(t))) - t * w(t) - zeta

    t = brentq(test, 0, 0.1, xtol=1e-15)
    return t, w(t)


def limits(lo, hi, zmin, zmax):
    small = branches(hi, zmin)[0]
    big = branches(lo, zmax)[0]
    wmin = asin(sqrt(lo / (1 - small**2)))
    wmax = asin(sqrt(hi / (1 - big**2)))
    assert cos(2 * wmin) < 0 and cos(2 * wmax) > -0.0001
    return {
        "tilt": [small, big],
        "omega": [wmin, wmax],
        "exchange": [wmin * sqrt(1 - big**2), wmax * sqrt(1 - small**2)],
        "detuning": [small * wmin, big * wmax],
        "interval": [wmin / atanh(big), wmax / atanh(small)],
    }


def mismatch(d, phases):
    # All non-outlet leaves have the same active detuning sign
    # and degree, so equal differences of depths give equal ratios.
    leaves = [k for k in phases if d[k]]
    sets = {}
    for a, b in product(leaves, repeat=2):
        sets.setdefault(d[a] - d[b], []).append(phases[a] / phases[b])
    return max(
        abs(np.angle(p / q)) for row in sets.values() for p, q in product(row, repeat=2)
    )


def measure(g, f, err, pilot):
    p = pilot["sites"][0]["plain"][1] / DEN
    degree = g.degree(LOCAL[0])
    lo, x, hi = [1 - (p + i * EPS) ** (1 / degree) for i in [1, 0, -1]]
    assert (
        max(
            abs(abs(f[j, j]) - (1 - x) ** (g.degree(k) / 2))
            for j, k in enumerate(LOCAL)
        )
        < err + 10 * EPS
    )
    leaves = [k for k in LOCAL if g.degree(k) == 1]
    unit = {k: f[j, j] / abs(f[j, j]) for j, k in enumerate(LOCAL) if k in leaves}
    phase_error = asin(
        err / min(abs(f[LOCAL.index(k), LOCAL.index(k)]) for k in leaves)
    )
    depth = dict(nx.all_pairs_shortest_path_length(g))
    residual = {k: mismatch(depth[k], unit) for k in LOCAL}
    candidates = [k for k, v in residual.items() if v <= 4 * phase_error]
    if len(candidates) != 1:
        raise ValueError("The leaf returns do not identify a unique exterior")
    (root,) = candidates
    a, b = ([k for k in leaves if depth[root][k] == i] for i in [3, 4])
    assert root in leaves and len(a) == len(b) == 2
    z = (unit[root] / unit[a[0]]) * (unit[b[0]] / unit[a[0]]) ** 3
    zeta = abs(np.angle(z)) / 2
    radius = 4 * phase_error
    bounds = limits(lo, hi, zeta - radius, zeta + radius)
    t, w = branches(x, zeta)
    return {
        "outlet": root,
        "residual": residual,
        "degree": degree,
        "transfer": x,
        "turn": np.angle(z) / 2,
        "turn_error": radius,
        "exchange": w * sqrt(1 - t * t),
        "detuning": t * w,
        "interval": w / atanh(t),
        "bounds": bounds,
    }
