"""Check the algebraic calculation against normalized observer contrasts."""

import json
from itertools import combinations_with_replacement
import numpy as np
import sympy as s
from . import angular_form as a
from . import angular_sign as z
from . import angular_meter as meter


def test_exact_sign_and_launch():
    saved = json.loads(a.OUT.read_bytes())
    assert a.report() == saved
    assert json.loads(z.OUT.read_bytes()) == z.report()
    assert z.report()["pilot"] == saved["pilot"]["slope"]
    assert saved["pilot"]["scalar"][1] == saved["reflected"]["scalar"][1]
    assert saved["pilot"]["centre_idle"] - saved["reflected"]["centre_idle"] > 0.119
    for reflected in (False, True):
        num, d, deriv, _, _ = a.proof(reflected)
        # Independent sign test by positive-ray substitution and Descartes' rule.
        t = s.Symbol("t")
        deg = s.degree(deriv, a.P)
        coeffs = s.Poly(
            sum(
                x * (1 + 3 * t) ** i * (1 + t) ** (deg - i) / 6**i
                for (i,), x in s.Poly(deriv, a.P).terms()
            ),
            t,
        ).all_coeffs()
        assert all(a.sign(c) == (-1 if reflected else 1) for c in coeffs)
        assert s.degree(num, a.P) <= 8 and s.degree(d, a.P) <= 4
    v = np.array(a.jets() @ a.launch(), complex)
    m = a.m
    tangent = np.column_stack((np.zeros(3), np.eye(3), 2 * m.CENTRE))
    jets = np.vstack((m.feature(m.CENTRE), m.FRAME @ tangent, [0, 0, 0, 0, 1]))
    np.testing.assert_allclose(v, jets @ m.settings(), rtol=0, atol=1e-12)


def test_fifteen_real_comparisons_predict_new_angles():
    cal = a.m.settings()
    for turn in [np.eye(5), np.array(a.control(), complex)]:
        profiles = cal @ turn.T
        norms = np.linalg.norm(profiles, axis=1)
        units = profiles / norms[:, None]
        measured = np.zeros((2, 3, 5, 5))

        def panels(x, y):
            readings = meter.read(x, y)
            return np.stack(
                (
                    readings[:, 2:4].sum(axis=1),
                    np.vdot(y, x).real - readings[:, [0, 1, 4, 5, 6, 7, 8]].sum(axis=1),
                )
            )

        for i, j in combinations_with_replacement(range(5), 2):
            c = panels(units[i], units[j])
            measured[:, :, i, j] = measured[:, :, j, i] = c * norms[i] * norms[j]
        for x, y in (
            (a.m.CENTRE, [0.09, 0.18, -0.27]),
            ([-0.31, -0.23, 0.15], [0.24, 0.1, -0.16]),
        ):
            u, v = [a.m.feature(np.array(z)) for z in (x, y)]
            r1, r2 = u @ profiles, v @ profiles
            x1, x2 = r1 / np.linalg.norm(r1), r2 / np.linalg.norm(r2)
            pred = (u @ measured @ v) / np.sqrt((u @ measured @ u) * (v @ measured @ v))
            actual = panels(x1, x2) / np.sqrt(panels(x1, x1) * panels(x2, x2))
            np.testing.assert_allclose(pred, actual, rtol=0, atol=5e-13)
            np.testing.assert_allclose(actual[0], actual[1], rtol=0, atol=5e-13)
