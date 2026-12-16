"""Check the two transports without differentiating a sign spectrum."""

import json
from math import pi, sqrt
import numpy as np
from . import survey_marks as sm


def test_marker_calibration():
    r = sm.report()
    saved = json.loads(sm.OUT.read_text())
    assert abs(saved.pop("all_plus_140") - r.pop("all_plus_140")) < 1e-13
    assert r == saved
    assert set(r["changed_matched_direct"]) == {"1Z", "2Z", "YZ", "WZ"}
    h = sm.sr.H
    where = sm.sr.points()
    phi = (1 + sqrt(5)) / 2
    for key, s in r["matched_squares"].items():
        a, b = key
        d = where[a][1] - where[b][1]

        def sq(v):
            return (1 + h) * (v @ v) - h * v.sum() ** 2

        assert abs(sq(d) - s) < 1e-10
        f = d + np.array([phi, phi, 2]) if b == "Z" else d
        assert abs(sq(f) - r["changed_matched_direct"].get(key, [s, s])[1]) < 1e-10


def test_one_local_return():
    r = sm.report()
    p = r["direct_vs_inverse"]
    assert sm.charts._opposites()[8] == 11 and sm.charts._opposites()[10] == 9
    assert p["11"]["return_square"] == 0
    assert abs(p["10"]["return_square"] - (2 - 2 / sqrt(5))) < 1e-11
    c = np.cos(pi / 12) ** 2 + np.sin(pi / 12) ** 2 / sqrt(5)
    assert abs((4 * c * c - 1) / 3 - p["10"]["signs"][1]) < 1e-11
    assert 0.0009 < r["all_plus_140"] < 0.001
    assert np.max(abs(sm.turn(8) @ sm.turn(11) - np.eye(3))) < 2e-14


def test_wrong_chart_for_unit_curvature():
    # Direct-source blank at Z, then change all sectional curvatures at unit
    # rate. No station motion. Read the derivative with the other chart.
    import sympy as sp

    root = sp.sqrt(5)
    h = root / 5
    g = (1 + h) * sp.eye(3) - h * sp.ones(3)
    phi = (1 + root) / 2
    x, d, e = sm.sr.exact("123456Z")
    for direct in (False, True):
        rows = sp.Matrix(x)
        if direct:
            rows[-1, :] = rows[-1, :] - sp.Matrix([[phi, phi, 2]])
        edges = list(sm.combinations(range(7), 2))
        k = []
        for i, j in edges:
            m = rows[[i, j], :]
            k.append(sp.expand((m * g * m.T).det()))
        inferred = 2 * ((d - h * e) * sp.Matrix(k))[0] / g.det()
        assert sp.simplify(inferred - (20 - 4 * root if direct else 6)) == 0
