"""Certify a free Duet cancellation through first reunion without a booked opening."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import isqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve

from model.candidate_laws.duet.openwave import first_light

from . import rim_field as field

UNIT = 10**9


@lru_cache(maxsize=3)
def moves(possibly_lower):
    """Use only the original two sites as exceptions in the First Light opening."""
    d = field.distances()
    first_light.maps(d == 1, d)
    n = len(field.P)
    index = {p: k for k, p in enumerate(field.P)}
    result = []
    for k, (i, j) in enumerate(field.P):
        for a, b in ((i, j), (j, i)):
            for v in np.flatnonzero(d[a] == 1).tolist():
                stop = v == b
                dest = n + v if stop else index[tuple(sorted((b, v)))]
                upper = int(a >= possibly_lower) + int(v >= possibly_lower)
                lo = first_light.rates(13 + int(stop), upper)[0]
                hi = first_light.rates(13 + int(stop), 2)[1]
                result.append((k, dest, lo, hi))
    return result


def terminal():
    """Integer approximants in units of 1/UNIT with errors 20 and 64 units."""
    g = isqrt(5 * UNIT**2)
    dot = (UNIT, g // 3, UNIT // 3, (-UNIT) // 3, (-g - 1) // 3, -UNIT)
    r = isqrt((UNIT + dot[1]) * UNIT // 2)
    cos = [(dot[a] + dot[b]) * UNIT // (2 * r) for a, b in field.distances()[[0, 1]].T]
    return [int(x) for x in cos], [
        (3 * int(x) ** 2 - UNIT**2) // (2 * UNIT) for x in cos
    ]


def potential(width, values, sign):
    """Propose with floating point, verify both the boundary and drift in integers."""
    edges = moves(width)
    n = len(field.P)
    start = field.P.index((0, 1))
    i, j, lo, hi = np.asarray(edges).T
    inside = j < n
    r = hi / first_light.RATE
    terminal = np.array(values, dtype=float) / UNIT
    for _ in range(32):
        h = csr_matrix((-r[inside], (i[inside], j[inside])), shape=(n, n))
        h.setdiag(np.bincount(i, weights=r))
        rhs = np.bincount(
            i[~inside], weights=r[~inside] * terminal[j[~inside] - n], minlength=n
        )
        # Add a strict slack at every transient placement for integer rounding.
        v = spsolve(h, rhs + sign * 50 / UNIT)
        diff = np.r_[v, terminal][j] - v[i]
        update = np.where(sign * diff > 0, hi, lo) / first_light.RATE
        if np.array_equal(update, r):
            break
        r = update
    x = [round(float(t) * UNIT) for t in v] + values
    drift = [0] * n
    for a, b, low, high in edges:
        delta = x[b] - x[a]
        drift[a] += delta * (high if sign * delta > 0 else low)
    assert all(sign * z <= 0 for z in drift)
    return Fraction(x[start], UNIT)


def bounds(width):
    out = []
    for v, error in zip(terminal(), (20, 64), strict=True):
        out.append([potential(width, [x + s * error for x in v], s) for s in (-1, 1)])
    return out


def joint_upper(shared):
    """Keep the one readiness factor per home common to all incident moves."""
    graph = field.distances()
    n = len(field.P)
    ends = np.empty((n, 6, 2), dtype=int)
    for k, (i, j) in enumerate(field.P):
        steps = [(a, b) for a in (i, j) for b in np.flatnonzero(graph[a] == 1)]
        local = sorted({h for step in steps for h in step})
        ends[k] = [[local.index(a), local.index(b)] for a, b in steps]
    source, target, _, _ = np.asarray(moves(20)).T
    internal = target < n
    # A corner fixes each endpoint at score zero or gamma. Duplicates
    # when the neighbourhood has <8 homes are harmless.
    corners = np.array(list(product((0, 1), repeat=8)))
    scores = corners[:, ends].sum(axis=-1)
    price = (13 + (~internal).astype(int) * int(not shared)).reshape(n, 6)
    table = np.array([[first_light.rates(p, u) for u in range(3)] for p in (13, 14)])
    boxes = table[price - 13, scores]
    trial = boxes.mean(axis=-1) / first_light.RATE
    rates = trial[0].ravel()
    boundary = [x + 20 for x in terminal()[0]]
    for _ in range(32):
        h = csr_matrix(
            (-rates[internal], (source[internal], target[internal])), shape=(n, n)
        )
        h.setdiag(np.bincount(source, weights=rates))
        rhs = np.bincount(
            source[~internal],
            weights=rates[~internal]
            * np.asarray(boundary)[target[~internal] - n]
            / UNIT,
            minlength=n,
        )
        v = spsolve(h, rhs + 50 / UNIT)
        diff = (np.r_[v, np.array(boundary) / UNIT][target] - v[source]).reshape(n, 6)
        best = (trial * diff).sum(axis=2).argmax(axis=0)
        update = trial[best, np.arange(n)].ravel()
        if np.array_equal(update, rates):
            break
        rates = update
    # Use Python integers throughout the certificate. Intermediate
    # products can exceed the range of a signed 64-bit integer.
    values = [round(float(t) * UNIT) for t in v] + boundary
    jump = np.array(
        [values[b] - values[a] for a, b in zip(source, target, strict=True)],
        dtype=object,
    ).reshape(n, 6)
    directed = np.where(jump > 0, boxes[..., 1], boxes[..., 0])
    assert (directed.astype(object) * jump).sum(axis=2).max() <= 0
    return Fraction(values[field.P.index((0, 1))], UNIT)


def collect():
    if not __debug__:
        raise RuntimeError("Enable checks")
    known, partial, arbitrary = map(bounds, (0, 2, 20))
    mixture = [
        [(87 * x + 13 * y) / 100 for x, y in zip(a, b, strict=True)]
        for a, b in zip(known, partial, strict=True)
    ]
    assert mixture[1][0] ** 11 > mixture[0][1] ** 19
    result = {
        key: [[float(x) for x in row] for row in table]
        for key, table in (
            ("upper", known),
            ("source", partial),
            ("combined", mixture),
            ("independent_bounds", arbitrary),
        )
    }
    result["common_factors"] = [float(joint_upper(t)) for t in (False, True)]
    return result


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
