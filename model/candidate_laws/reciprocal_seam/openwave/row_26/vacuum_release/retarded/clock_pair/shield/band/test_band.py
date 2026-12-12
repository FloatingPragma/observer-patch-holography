"""Alternative checks of prices, ground interference and stationary controls."""

import json

import numpy as np
from sympy import Rational

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield.band import (
    price as p,
    read as r,
)


def test_charge_departures():
    words, dep = p.component()
    assert len(words) == 90 and len(dep) == 96
    assert [sum(r.label(w) == j for w in words) for j in range(3)] == [30] * 3
    # sqrt(3)/pi, enclosed from 1.73205080 < sqrt(3) < 1.73205081,
    # and 3.14159265 < pi < 3.14159266.
    endpoints = [Rational(173205080, 314159266), Rational(173205081, 314159265)]
    for d in dep.values():
        assert d.diff(p.Z, 2) == 0
        lo, hi = sorted(d.subs(p.Z, t) for t in endpoints)
        assert lo > Rational(1, 8000) or hi < -Rational(1, 8000)
        assert -1 < lo <= hi < 1
    assert min(d.subs(p.Z, endpoints[0]) for d in dep.values()) < -Rational(4, 1000)


def test_uniform_projection():
    w, _ = p.component()
    h, y, terms = r.operators(w)
    q = np.array([[float(r.label(v) == i) for i in range(3)] for v in w]) / np.sqrt(30)
    base = np.diag([17.0, 16.0, 17.0])
    base[0, 1] = base[1, 0] = base[1, 2] = base[2, 1] = -r.F / 2
    r.close(h @ q, q @ base)
    for j, side in enumerate([2, 0]):
        edge = (2 * j, 2 * j + 1)
        detector = sum(terms[((edge, s),)] for s in (-4, 4))
        t = np.zeros((3, 3))
        t[1, side] = t[side, 1] = (-1) ** j / 24
        r.close(q.T @ detector @ q, t)


def test_stationary_readings():
    data = r.data()
    saved = json.loads((r.HERE / "readings.json").read_text())
    r.close(data["fractions"], saved["fractions"])
    g, a, b = data["results"].values()
    r.close(g["work"], 16.5 - np.sqrt(0.25 + r.F**2 / 2))
    r.close(g["inward_factor"], -(r.F**2) / (24 * (1 + 2 * r.F**2)))
    for prop in ("work", "mobility", "source", "charges"):
        r.close(a[prop], b[prop])
    assert all(m["mobility"] > 0 for m in data["modes"])
    for r0, r1, r2 in zip(g["inward"], a["inward"], b["inward"], strict=True):
        assert (
            r0["acceleration"] < 0 and r1["acceleration"] > 0 and r2["acceleration"] < 0
        )
        assert abs(r1["acceleration"] + r2["acceleration"]) < 1e-20
