"""Exact tap comparison and direct 404-holder tests."""

import json
from pathlib import Path
import sympy as sp
import numpy as np

from . import silent_pair as p
from ..action_probe import difference


def test_lag_algebra():
    i = sp.I
    # Tap columns 0,2. Gram and one-step overlap matrices in that order.
    e = sp.Matrix([[4, 1 + i], [1 - i, 4]]) / 4
    d = sp.Matrix([[4, -1 + i], [-1 - i, 4]]) / 4
    a = sp.Matrix([[2 - 2 * i, 2 + 2 * i], [1 - i, 2 - 2 * i]]) / 4
    b = sp.Matrix([[4 - 12 * i, 4 + 12 * i], [-1 - i, 4 - 12 * i]]) / 16
    x = 2 * sp.diag(1, -1) / 3
    y = sp.sqrt(2) * sp.Matrix([[0, -1 - i], [1 - i, 0]]) / 3

    def pair(x, y):
        return sp.expand(sp.trace(x.H * a * y * b.T))

    def same(x, y):
        assert (x - y).applyfunc(sp.expand) == sp.zeros(2)

    re = x * d.T * x.H
    rd = x.T * e.T * x.conjugate()
    same(re, y * d.T * y.H)
    same(rd, y.T * e.T * y.conjugate())
    same(x * d.T * y.H, y * d.T * x.H)
    same((2 * re * e - sp.eye(2)) * x, 4 * sp.sqrt(2) * y / 9)
    assert sp.expand(sp.trace(re * e)) == 1
    assert sp.expand((re * e).det()) == sp.Rational(49, 324)
    assert pair(x, y) == pair(y, x)
    assert -sp.im(pair(x, x)) * 3 == 2 and -sp.im(pair(y, y)) * 9 == 5

    # Classical matched or opposite lottery preserving the outside count.
    def pert(z):
        return sp.Matrix([[0, z], [z.conjugate(), 0]]) * 2 / 9

    for sign in (-1, 0, 1):
        score = 0
        for coin in (-1, 1):
            r = re + coin * pert(1 - i)
            t = rd + coin * sign * pert(1 + i)
            for m, g in ((r, e), (t, d)):
                assert sp.expand(sp.trace(m * g)) == 1
                assert sp.expand(m.det()) > 0 and m[1, 1] * 9 == 4
            score -= sp.im(sp.expand(sp.trace(a * r) * sp.trace(b * t))) / 2
        assert 81 * score == 49 - 2 * sign


def test_no_position_report_on_e_detects_the_lottery():
    history = p.d.evolution(360)
    e, d = history[360].T
    u, v = history[362].T
    np.testing.assert_allclose(((1 - 1j) * e * u.conj()).real, 0, atol=1e-14)
    np.testing.assert_allclose(
        np.linalg.norm(u[e == 0]) ** 2, 7 / 8, atol=1e-14, rtol=0
    )
    np.testing.assert_allclose(
        np.linalg.norm(v[d == 0]) ** 2, 3 / 4, atol=1e-14, rtol=0
    )


def test_direct_guide_and_team_readings():
    saved = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    for k, (x, y) in enumerate(p.arms()):
        for a, b in ((x, y), (x.T, y.T)):
            np.testing.assert_allclose(
                a @ a.conj().T, b @ b.conj().T, atol=1e-13, rtol=0
            )
        for j, z in enumerate((x, y)):
            actual = p.compare(z)
            for key, v in actual.items():
                np.testing.assert_allclose(
                    v, saved["rows"][k][j][key], atol=1e-9, rtol=0
                )
            if k == 0:
                np.testing.assert_allclose(
                    actual["both_outside"], [7 / 48, 0][j], atol=1e-13
                )
                np.testing.assert_allclose(
                    actual["M"] / p.d.N,
                    5 / 9 + 16 * actual["both_outside"] / 21,
                    atol=1e-13,
                )
            m = p.compare(x)["M"]
            np.testing.assert_allclose(
                p.s.decode(p.s.measure(z), 0.5)[0], m, atol=1e-8, rtol=0
            )
            np.testing.assert_allclose(
                difference.recover(difference.observed(z), 360)["M"],
                m,
                atol=1e-8,
                rtol=0,
            )
