"""Independent circulation, signed phase and stress controls for the three faces."""

import json
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import log, pi

import numpy as np
import pytest
import sympy as sp

from . import q_strip as s


def test_held_predictions_and_all_outcomes():
    report = s.report()
    for k, rates in report["return_order_controls"].items():
        assert abs(s.infer_angle(rates) - int(k) / 6) < 2e-15
    assert json.loads(json.dumps(report)) == json.loads(s.OUT.read_bytes())
    assert tuple(report["trials"]) == ("AD", "AC", "BD", "BC")
    for row in report["trials"].values():
        np.testing.assert_allclose(
            row["kinetic"], [1 / 6, 1 / 3, 1 / 6], atol=2e-15, rtol=0
        )
        for key, (a, b, c) in report["pulse_multiples"].items():
            # Momentum impulse divided by each kinetic coefficient.
            q, m, k, l = F(a), -F(a + b + c, 2), F(b), F(c)
            assert list(map(F, row["response"][key])) == [
                q,
                m,
                k,
                l,
                m - q,
                m - k,
                m - l,
            ]
            assert q + 2 * m + k + l == 0
        assert list(map(F, row["response"]["uniform"])) == [1, 1, 1, -4, 0, 0, 5]
        assert list(map(F, row["response"]["equal_flux"]))[:3] == [1, F(1, 2), 1]


def test_controlled_order_in_the_field_and_the_branch():
    # Unit circulation raises all three addressed seam readings by one.
    panel, h, visits, indices = s.q.apparatus()
    g = panel.chart
    for i, sign in product(indices, (-1, 1)):
        start = s.q.sharp(h, visits, i, False)
        field, _ = s.q.fb.step(g, (start, [F()] * len(g.area)))
        shifted = field.copy()
        for d in g.boundary[3]:
            s.q.fb.add(shifted, d, sign)
        for d in s.READS:
            # A unit circulation on the outgoing face also fixes a
            # detector unit at its own appointed read. No phase control.
            ref = field.copy()
            for side in g.boundary[g.index[d]]:
                s.q.fb.add(ref, side, 1)
            assert ref[d] - field[d] == 1
        for d in s.PULSES:
            assert shifted[d] - field[d] == sign
            x = float(field[d]) + np.array([-3.0, -0.3, 1.7, 4.9])
            weights = np.array([0.23, 0.34, 0.31, 0.12])
            # Pointwise in E after matching the two translated records.
            for value in [1 / 6, -4 / 6]:
                early = np.exp(-1j * value * x)
                late = np.exp(-1j * value * (x + sign))
                z = np.vdot(early, weights * late)
                assert abs(z - exp(-1j * value * sign)) < 2e-15
                assert (
                    abs(s.infer_angle(s.order_signs(value, 0.91 * exp(0.46j))) - value)
                    < 2e-15
                )
    with pytest.raises(ValueError, match="unresolved"):
        s.infer_angle(s.order_signs(1 / 6, 0))
    # Same complex fringe with one extra turn. Even the electric
    # contrast can then be held by changing the common bracket scale.
    large = 1 / 6 + 2 * pi
    np.testing.assert_allclose(
        s.order_signs(large), s.order_signs(1 / 6), rtol=0, atol=2e-15
    )
    assert large * (18 / (1 + 12 * pi)) == pytest.approx(18 / 6)


def test_gate_gain_calibrates_separately_from_kinetic_change():
    p, h, v, ids = s.q.apparatus()
    g = p.chart
    e = s.q.sharp(h, v, ids[0], False)
    first = s.q.fb.step(g, (e, [F()] * len(g.area)))
    for k, gains in [(18, (F(3, 2), F(2, 3))), (36, (F(1, 2), F(1, 2)))]:
        drives = [s.UNIT * r for r in gains]
        shots = [
            s.response(g, first, (drives[0], 0, 0), k),
            s.response(g, first, (0, drives[1], 0), k),
        ]
        actual = s.coefficient([s.order_signs(d) for d in drives], shots)
        np.testing.assert_allclose(actual, [3 / k, 6 / k, 3 / k], rtol=0, atol=3e-15)
        if k == 36:
            assert shots[0][0] == shots[1][2] == 1
            assumed = s.coefficient([s.order_signs(s.UNIT)] * 2, shots)
            np.testing.assert_allclose(
                assumed, 2 * np.array(actual), rtol=0, atol=3e-15
            )
    bounds = s.tolerances(1e-6, 0.9)
    assert 0.16666335 < bounds["end"][0] < 1 / 6 < bounds["end"][1] < 0.16666998
    assert 0.33332638 < bounds["middle"][0] < 1 / 3 < bounds["middle"][1] < 0.33334029


def test_external_normalization_term_in_a_local_inertial_frame():
    # At one event choose normal coordinates with signature (-,+,+).
    # Keep mixed second derivatives and all derivatives of Z.
    u = sp.Matrix(sp.symbols("a b c"))
    z = sp.Symbol("Z")
    dz = sp.Matrix(sp.symbols("i j k"))
    a, b, c, d, e, f = sp.symbols("aa ab ac bb bc cc")
    h = sp.Matrix([[a, b, c], [b, d, e], [c, e, f]])
    g = sp.diag(-1, 1, 1)
    square = (u.T * g * u)[0]
    eom = (dz.T * g * u)[0] + z * (g * h).trace()
    stress = z * (g * u * u.T - sp.eye(3) * square / 2)
    for j in range(3):
        div = sum(
            stress[i, j].diff(z) * dz[i]
            + sum(stress[i, j].diff(u[k]) * h[i, k] for k in range(3))
            for i in range(3)
        )
        assert sp.expand(div - u[j] * eom + dz[j] * square / 2) == 0


def test_hidden_scale_requires_transfer_and_the_bound_is_tight():
    # Equal fractional shifts t with opposite signs. Groups X then Y.
    for t in (F(1, 10), F(1, 2), F(3, 5)):
        aq = (1 - t, 1 + t)
        ab = aq[::-1]
        zq2, zb2 = [tuple(1 / a for a in group) for group in (aq, ab)]
        assert all(z * a == 1 for z, a in zip(zq2, aq, strict=True))
        assert all(z * b == 1 for z, b in zip(zb2, ab, strict=True))
        assert zq2[0] * zb2[1] / (zb2[0] * zq2[1]) == ((1 + t) / (1 - t)) ** 2
        # Integral of |div T| / |Z (grad phi)^2 / 2| on a log-linear path.
        first, second = [log(q / b) / 2 for q, b in zip(zq2, zb2, strict=True)]
        assert abs(first) + abs(second) == pytest.approx(log((1 + t) / (1 - t)))
