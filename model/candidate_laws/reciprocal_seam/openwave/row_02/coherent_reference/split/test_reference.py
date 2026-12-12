"""Check signal signs, alias restrictions and the remaining linear freedom."""

import json
from math import cos, sin, pi, sqrt

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.split import (
    reference as r,
)

DATA = json.loads(r.OUT.read_text())


def test_rates():
    assert r.run() == DATA
    for case in DATA["cases"].values():
        c, w, d = case["plates"]
        delta = w - c if case["fixed"] else 0
        chi = 2 * w - d
        assert abs(delta) < pi / 2 and abs(chi) < pi / 6
        for n, actual in enumerate(case["rates"]):
            expected = [
                0.5 + sin(n * delta) / 5,
                cos(n * chi + pi / 6) / 2,
                cos(n * chi - pi / 6) / 2,
            ]
            np.testing.assert_allclose(expected, actual, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        DATA["code_only_plus"],
        [0.5, 0.5, 0.5 - 3 * sqrt(3) / 50, 0.5 + 3 * sqrt(3) / 25],
        rtol=0,
        atol=1e-12,
    )


def test_linear_reference():
    a, b, d = sp.symbols("a b d")
    response = sp.Matrix([[-1, 1, 0], [0, 2, -1], [a, b, d]])
    assert response[:2, :].nullspace() == [sp.Matrix([1, 1, 2]) / 2]
    assert response.det() == -(a + b + 2 * d)
    # A loading comparison with the neutral companion is insensitive.
    assert response.subs({a: 0, b: 2, d: -1}).rank() == 2
    assert response.subs({a: 0, b: 1, d: 0}).rank() == 3


def test_neutral_control():
    # At zero central current every net stock change satisfies 2C=3W.
    changes = {(c, w) for c in range(-5, 6) for w in range(-5, 6) if 2 * c == 3 * w}
    assert changes == {(0, 0), (3, 2), (-3, -2)}
    data = DATA["neutral_sensitivity"]
    assert data["field"] == "5/36"
    for key, expected in (("first", 3 / 32), ("shifted", 7 / 32)):
        hit = data["controls"][key]
        x, y = hit["plus"]
        group = np.arctan2(2 * y - 1, 2 * x - 1) - 5 / 108
        delta, chi = DATA["cases"][key]["decoded"]
        assert abs((group + 3 * delta + chi) / 5 - expected) < 1e-12
        assert hit["recovered"] == expected
    assert DATA["weak_price"] is None
