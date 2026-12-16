"""Undisturbed local stock histograms on the moving-lower experiment."""

from fractions import Fraction as F
from functools import cache
import json
from pathlib import Path

import numpy as np

from . import material_ping as m

OUT = Path(__file__).with_suffix(".json")


def effect(u, v, den):
    """Columns are the L,R amplitudes, multiplied by den. Return coefficients of 1,z,x,y."""
    a, b = u.T
    c, d = v.T
    rr = b @ b + d @ d
    return np.array(
        [
            F(n, den * den)
            for n in (rr, a @ a + c @ c - rr, a @ b + c @ d, c @ b - a @ d)
        ],
        dtype=object,
    )


@cache
def hist(d, occupied):
    s, x, y = m.guide()
    home = 9 - 2 * d
    if occupied:
        gate = np.isin(y, [home - 1, home])
    else:
        s = m.Sector(s.edges, dict.fromkeys(m.E, 1) | {m.E[0]: 5}, [-2] * len(s.edges))
        x = np.array([m.E.index(s.owners[w.index(5)]) for w in s.words])
        gate = np.ones_like(x)
        y = np.full_like(x, -1)
    # Begin *after* A. Occupied columns have norm sqrt(2), weighted by p.
    u = ((x[:, None] == [8, 9]) * gate[:, None]).astype(object)
    v = np.zeros_like(u)
    den = 1
    out = []
    for h in range(1, 2 * d + 3):
        for k in s.layers[h % 2]:
            a, b = u[s.swaps[k]], v[s.swaps[k]]
            u, v = u + a + v - b, v + b - u + a
            den *= 2
        out.append(
            [effect(u[i], v[i], den) for i in (y == home, x == home, x == 10 - d)]
        )
    return np.array(out, dtype=object)


def forms(d):
    base, live = hist(d, False), hist(d, True)
    return (
        live[:, 0],
        base[:, 1],
        live[:, 1] - 2 * base[:, 1],
        live[:, 2] - 2 * base[:, 2],
    )


def inverse(d, early, late):
    """Input only the two home frequencies (2,5) on each stop."""
    c, b, k, _ = forms(d)
    i, j = 2 * d - 2, 2 * d
    z = (early[1] - float(b[i, 0])) / float(b[i, 1])
    p = early[0] / float(c[i, 0] + c[i, 1] * z)
    if p <= 0:
        raise ValueError("unilluminated")
    mat = np.array([c[j], b[j] + p * k[j]], float)
    x, y = np.linalg.solve(
        mat[:, 2:], np.array([late[0] / p, late[1]]) - mat[:, :2] @ [1, z]
    )
    return [float(t) for t in [p, z, x, y]]


def cross(a, b):
    return a[2] * b[3] - a[3] * b[2]


def row(d, p):
    c, b, k, w = forms(d)
    i, j = 2 * d - 2, 2 * d
    trials = {}
    for name, z, x, y in [
        ("+", 0.5, 1, 0),
        ("i", 0.5, 0, 1),
        ("-", 0.5, -1, 0),
        ("mixed", 0.25, 0.3, -0.2),
    ]:
        ray = [1, z, x, y]
        readings = [
            [float(p * (c[t] @ ray)), float((b[t] + p * k[t]) @ ray)] for t in [i, j]
        ]
        inferred = inverse(d, *readings)
        weight, pop, re, im = inferred
        trials[name] = dict(
            home=readings,
            inferred=inferred,
            predicted=weight * ((d - 1) * pop - (re + im) / 2) / 4**d,
            direct=float(p * (w[d] @ ray)),
        )
    return dict(
        d=d,
        observer=m.E[9 - 2 * d],
        stops=[i + 1, j + 1],
        early=[list(map(str, v[i])) for v in (c, b, k)],
        late=[list(map(str, v[j])) for v in (c, b, k)],
        determinant=[str(cross(c[j], v[j])) for v in (b, k)],
        trials=trials,
    )


def report():
    p = m.edge_rate()
    return dict(
        manifest_sha256=m.waves.step.PIN,
        guide=list(m.E),
        edge_probability=p,
        cases=[row(d, p) for d in range(1, 5)],
        colour_only_at_d3={
            str(i + 1): list(map(str, r)) for i, r in enumerate(forms(3)[0])
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
