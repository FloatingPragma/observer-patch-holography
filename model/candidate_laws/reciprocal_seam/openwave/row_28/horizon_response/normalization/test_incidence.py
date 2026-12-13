"""Check the rank-one paths and two independent confounds."""

import json
from math import sqrt

import numpy as np
import sympy as sp

from . import incidence as i


def test_receipt_and_loss_sum():
    rows = i.read()
    assert json.loads((i.HERE / "lines.json").read_bytes()) == rows
    for name in i.LINES:
        a, b, c = name
        p, q = i.maximum(a, b), i.maximum(b, c)
        x, y, z = [sp.Matrix(i.MARKS[k]) for k in name]
        assert sp.simplify((x - p * y) / (1 - p) - (y - q * z) / (1 - q)) == sp.zeros(
            2, 1
        )
        assert sp.simplify((x - p * q * z).dot(x - p * q * z) - (1 - p * q) ** 2) == 0


def test_harmonic_in_arbitrary_frame():
    # Direct Cartesian elimination in arbitrary oblique coordinates.
    a, b, u, v, d = sp.symbols("a b u v d", positive=True)
    A, B, P, Q, D = (
        sp.Matrix(t) for t in ((-a, 0, 1), (b, 0, 1), (0, u, 1), (0, v, 1), (d, 0, 1))
    )
    s = A.cross(P).cross(B.cross(Q))
    t = A.cross(Q).cross(B.cross(P))
    incident = sp.factor(s.cross(t).dot(D))
    assert (
        sp.simplify(
            abs(incident / (a * d - b * (d + 2 * a))) - u * v * (a + b) * abs(u - v)
        )
        == 0
    )


def test_all_incidences_leave_shrinking_freedom():
    for scale in (1.0, 0.5):
        dots = {k: np.array(x, float) * scale for k, x in i.MARKS.items()}
        for name in i.LINES:
            matrix = np.array([[*dots[k], 1] for k in name])
            assert abs(np.linalg.det(matrix)) < 1e-13
        lapse_squared = 1 - dots["B"] @ dots["B"]
        assert abs(lapse_squared - (8 / 9 if scale == 1 else 35 / 36)) < 1e-13

    # The square-root chart in the first experiment bends one of the lines.
    def interior(n):
        x = np.array(i.MARKS[n], float)
        return x / sqrt(2 * (1 + sqrt(1 - x @ x)))

    assert abs(np.linalg.det([[*interior(n), 1] for n in "PSA"])) > 0.01


def test_asymmetric_axis():
    # Nontrivial projective transformations keep all eight incidences.
    for a, d in [(1.0, 1.0), (0.91, 1.0), (1.0, 0.9), (0.96, 0.98)]:
        k = 2 * a * d / (a + d)
        beta = (a - d) / (a + d)

        def transformed(n):
            x, y = map(float, i.MARKS[n])
            return [k * x / (1 + beta * x), k * y / (1 + beta * x)]

        for line in i.LINES:
            assert abs(np.linalg.det([[*transformed(n), 1.0] for n in line])) < 1e-13
        b = transformed("B")[0]
        assert abs(1 / b - 1 / a - 2 / d) < 1e-13
        assert (1 - b * b <= 8 / 9) == (a == d == 1.0)
