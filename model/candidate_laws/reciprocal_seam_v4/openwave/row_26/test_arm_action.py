"""Independent rephasing, sharp positive-score gap, and signed observer comparisons."""

import json
from math import sqrt

import numpy as np
import pytest
import sympy as sp

from . import arm_action as a


def test_exact_two_taps():
    # Cell calculation from the two release profiles, including a blank collar.
    _, f, _, _ = a.s.d.forms(20)
    step = (
        sp.Matrix(2 * f).applyfunc(
            lambda x: sp.Integer(round(sp.re(x))) + sp.I * sp.Integer(round(sp.im(x)))
        )
        / 2
    )
    v = sp.zeros(20, 2)
    v[8:12, :] = sp.Matrix([[sp.sqrt(2), 1], [sp.sqrt(2), 1], [0, -1], [0, -1]]) / 2
    assert (step.H * step).applyfunc(sp.expand) == sp.eye(20)
    lag = (v.H * step**2 * v).applyfunc(sp.expand)
    assert lag[0, 0] == (1 - sp.I) / 4
    assert lag[1, 1] == -(1 + sp.I) / 4
    R = (step + step.H) / 2
    S = (step - step.H) / (2 * sp.I)
    e = v[:, 0]
    z = (sp.eye(20) - step) * e
    assert (4 * e.H * R * e)[0].expand() == 2
    assert (z.H * z)[0].expand() == 1
    assert (4 * z.H * R * z)[0].expand() == -1
    assert (step.H * S * R * step - S * R).applyfunc(sp.expand) == sp.zeros(20)


def test_action_and_phase_sign():
    # Check variations off shell as well as on the observed first-step branch.
    rng = np.random.default_rng(26)
    _, f, _, _ = a.s.d.forms(24)
    w = 2 * (f + f.conj().T)
    x, y, z = rng.standard_normal((3, 24, 3)) + 1j * rng.standard_normal((3, 24, 3))

    def square(b):
        return np.vdot(b, w @ b).real

    def edge(b, c):
        return (square(c - b) - square(b - f @ b)) / 2

    h = 1e-5
    u = np.exp(-1j * h)
    phase = (edge(x, u * y) - edge(x, u.conjugate() * y)) / (2 * np.sin(h))
    assert phase == pytest.approx(-np.vdot(x, w @ y).imag, abs=1e-8)
    for middle, last in [(y, z), (f @ x, f @ f @ x)]:

        def action(t):
            return edge(x, middle + t * y) + edge(middle + t * y, last)

        drift = (action(h) - action(-h)) / (2 * h)
        predicted = np.vdot(y, w @ ((f + f.conj().T) @ middle - x - last)).real
        assert drift == pytest.approx(predicted, abs=1e-7)
    assert abs(drift) < 1e-7


def test_real_preparations_and_minimax():
    saved = json.loads(a.OUT.read_text())
    report = a.report()
    for run, old in zip(report["rows"], saved["rows"], strict=True):
        assert run["name"] == old["name"]
        for r, prev in zip(run["records"], old["records"], strict=True):
            assert r == pytest.approx(prev, rel=0, abs=1e-10)
            for name in ["joint_signs", "E_signs", "joint_action", "E_weighted"]:
                assert r[name] == pytest.approx(run["scan"], rel=0, abs=1e-10)
                assert r[name] == pytest.approx(old["scan"], rel=0, abs=1e-10)
    for stop in a.s.d.STOPS:
        assert np.linalg.norm(a.optimal(stop)) ** 2 == pytest.approx(
            1 / (1 + a.OVERLAP)
        )
    for row, target, p in zip(
        report["rows"][:3], [0.5, 0.25, 0.75], [0.5, 8 / 15, 8 / 17], strict=True
    ):
        assert row["scan"] == pytest.approx(target)
        for r in row["records"]:
            assert r["p_blank"] == pytest.approx(p)
            if row["name"] == "single":
                assert r["E_identity"] == pytest.approx(0.5)
            else:
                gap = abs(target - r["positive_two_tap_control"])
                assert gap == pytest.approx((0.5 - 1 / sqrt(8)) / 2)
                assert abs(target - r["E_identity"]) >= gap - 1e-10
