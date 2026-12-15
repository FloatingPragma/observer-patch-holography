"""Recover the entropy directly and check changes invisible to both cap means."""

import json
from fractions import Fraction as Q
from math import log

import numpy as np
import sympy as sp

from ...runner import check
from . import spin_control as r

c = r.c


def test_terminal_readings_and_nonnegative_deficit():
    data = r.report()
    check(data, json.loads(r.OUT.read_text()))
    w = r.n.basis()[0]
    upper = np.linalg.cholesky(w.T @ w).T
    x, y = r.n.sweep()
    f = (x + 1j * y) / 16
    target = c.equal_volume()
    for end, record in data["regions"].items():
        for key, sign in (("blank", 0), ("plus", 1), ("minus", -1)):
            src = r.source(end, sign)
            mat = upper @ src @ np.linalg.inv(upper)
            np.testing.assert_allclose(mat, mat.conj().T, atol=2e-14, rtol=0)
            assert np.linalg.eigvalsh(mat).min() > 0
            np.testing.assert_allclose(f @ src, src @ f, atol=3e-14, rtol=0)
            rho = r.partial(src, end)
            if not sign:
                np.testing.assert_allclose(rho, np.eye(27) / 27, atol=3e-14, rtol=0)
                continue
            a = record[key]["equal_volume"]
            np.testing.assert_allclose(
                a["angular_rates"], target[key]["angular_rates"], atol=3e-14, rtol=0
            )
            assert abs(a["dZ_from_angles"] - sign * target["dZ"]) < 1e-14
            ev = np.linalg.eigvalsh(rho)
            deficit = ev @ np.log(27 * ev)
            assert 5e-7 < deficit < 6e-7
            assert abs(deficit + a["logical_change"] + a["dZ_from_angles"]) < 1e-14
            assert a["logical_change"] * sign > 0


def test_complete_flag_and_last_two_visits():
    assert r.n.VISITS == ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB")
    np.testing.assert_allclose(
        sum(r.flag(i) @ r.flag(i) for i in (-1, 1)), np.eye(27), rtol=0, atol=1e-14
    )
    for i in (1, 2):
        v = r.visit(0, i)
        np.testing.assert_allclose(v @ r.flag(1), r.flag(1) @ v, atol=1e-14, rtol=0)
    for end in r.n.REGIONS:
        ref = r.read(r.partial(r.source(end, 0), end))
        for sign in (-1, 1):
            arm = r.monitored(end, sign)
            truth = np.array(r.REF + sign * r.EPS * r.ALT, float).ravel()
            np.testing.assert_allclose(arm["p"], truth, atol=2e-14, rtol=0)
            assert abs(arm["w"] - ref["w"]) + abs(arm["a"] - ref["a"]) < 1e-14
            assert (
                abs(
                    arm["angular_rates"][-1]
                    - ref["angular_rates"][-1]
                    - float(sign * r.EPS / 4)
                )
                < 2e-14
            )
            dz = sign * float(r.EPS) * (67 * log(2) - 42 * log(3))
            kl = truth @ np.log(truth / ref["p"])
            assert abs(arm["logical"] - ref["logical"] + dz + kl) < 1e-14


def test_strict_counterexample_by_rational_bounds():
    rows = sp.Matrix.hstack(sp.ones(4, 1), c.A, c.W)
    assert rows.rank() == 3 and r.ALT * rows == sp.zeros(1, 3)
    assert (r.ALT * sp.Matrix([sp.Rational(i, i + 2) for i in range(1, 5)]))[
        0
    ] == -sp.Rational(1, 30)
    assert (r.ALT * sp.Matrix([1, 2, 3, 4]))[0] == 3

    def bounds(n):
        z = Q(n - 1, n + 1)
        lo = sum(2 * z**k / k for k in range(1, 33, 2))
        return lo, lo + 2 * z**33 / (33 * (1 - z * z))

    base = list(map(Q, r.REF))
    diff = list(map(Q, r.ALT * r.EPS))
    h = max(abs(x / p) for p, x in zip(base, diff, strict=True))
    upper = sum(x * x / p for p, x in zip(base, diff, strict=True)) / (2 * (1 - h))
    slope = Q(r.EPS) * (67 * bounds(2)[0] - 42 * bounds(3)[1])
    assert h < 1 and upper < Q(48, 10**7) and slope - upper > Q(43, 10**7)
