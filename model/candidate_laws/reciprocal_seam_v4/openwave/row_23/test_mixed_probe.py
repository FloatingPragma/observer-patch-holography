"""Algebraic matching, full-word sign readouts, and an independent impulse."""

import json

import numpy as np
import pytest
import sympy as s

from . import mixed_probe as m
from ..row_27 import probe_change as imp


def test_contact_and_translation():
    x, y = s.symbols("x y", real=True)
    a, b = (1 - s.I) / 2, (1 + s.I) / 2

    def mode(k):
        u = (2 * k * k - 1 + 2 * s.I * k) / (2 * k * k + 2 * k + 1)
        return u, a + b * u, b + a * u

    u, left, r = mode(x)
    v, h, k = mode(y)
    z = u / s.conjugate(u)
    freq = (2 * x * x - s.I) / (2 * x * x + s.I)
    assert s.cancel(z * left - u * r) == 0
    assert s.cancel(left * r - freq * u) == 0
    assert (
        s.cancel(-s.diff(freq, x) * z / (freq * s.diff(z, x)) - 2 * x / (2 * x * x + 1))
        == 0
    )

    def scattering(phase):
        return -(phase * v - left * k) / (phase * u - h * r)

    assert s.cancel(scattering(1) - (x - y - s.I) / (x - y + s.I)) == 0
    assert s.cancel(scattering(-s.I) + 1) == 0
    control = scattering(-1).subs(y, -x)
    assert s.cancel(-2 * s.I * x * (1 - control) / (1 + control) + 2 * x * x) == 0


def unpack(data):
    d = np.asarray(data)
    return d[..., 0] + 1j * d[..., 1]


def test_rate_replay_and_gain_control():
    sing, pair = m.words(False), m.words(True)
    for row in json.loads(m.OUT.read_bytes())["trials"]:
        x = row["setting"]
        phase = -1 if row["branch"] == "contact_sign" else 1
        parity = -1 if row["branch"] == "antisymmetric" else 1
        pilot, arms = m.signals(sing, pair, x, phase, parity)
        assert m.pack(pilot) == row["one"]
        assert m.pack(arms) == row["pair"]
        assert np.min(abs(pilot[:, 0, :])) > 0.13
        assert np.min(abs(arms[:, 0])) > 0.019
        assert abs(np.angle(pilot[0, 0, 2] / pilot[0, 0, 0]) - row["pitch"]) < 1e-12
        ratios = arms[:, 1:] / arms[:, :1]
        eig = np.prod(pilot[:, 2, 0] / pilot[:, 0, 0])
        assert np.max(abs(ratios)) < 2
        assert np.min(abs(ratios - eig ** np.array([1, 3]))) > 0.13
        assert m.read(pilot, arms, 1)[2] == pytest.approx(row["denominator"])
        assert m.read(pilot, arms, 2)[0] == pytest.approx(complex(*row["held"]))
        for slot in (1, 2):
            p = unpack(row["one"]) * np.array([0.2j, 0.4 - 0.3j, -1.2])
            q = unpack(row["pair"]) * np.array([[0.3 + 0.1j], [-1j]])
            sc, d, den = m.read(p, q, slot)
            assert den > 0.35
            assert d == pytest.approx(2 * x, abs=1e-10)
            assert sc == pytest.approx(complex(*row["scatter"]), abs=1e-10)
            got = m.measured_contact(p, sc)
            assert got == pytest.approx(phase * (1 if parity == 1 else -1j), abs=1e-10)
            assert got == pytest.approx(complex(*row["contact"]), abs=1e-10)
            if parity == 1:
                g = -1j * d * (1 - sc) / (1 + sc)
                assert g == pytest.approx(1 if phase == 1 else -2 * x * x, abs=1e-9)
                assert g == pytest.approx(complex(*row["coupling"]), abs=1e-9)
            else:
                assert row["coupling"] is None
        if x == 2 and parity == phase == 1:
            broken = arms.copy()
            broken[0, 1] *= 1.1
            assert abs(m.read(pilot, broken, 1)[0] - sc) > 0.05


def test_predict_other_modes_and_localized_impulse():
    sing, pair = m.words(False), m.words(True)
    for phase in [1, -1, 1j]:
        pilot, arms = m.signals(sing, pair, 2, phase)
        tau = m.measured_contact(pilot, m.read(pilot, arms, 1)[0])
        for x in (1.5, 3):
            pilot, arms = m.signals(sing, pair, x, phase)
            u, v = pilot[:, 0, 1] / pilot[:, 0, 0]
            left, h = pilot[:, 1, 0] / pilot[:, 0, 0]
            r, k = pilot[:, 1, 1] / pilot[:, 0, 0]
            expected = -(tau * v - left * k) / (tau * u - h * r)
            assert m.read(pilot, arms, 2)[0] == pytest.approx(expected, abs=1e-12)
        # The local pulse is ordered-colour transmission. This calibration uses
        # the same scalar phase on both exchange channels, checked independently.
        p, q = m.signals(sing, pair, 2, phase, -1)
        assert m.measured_contact(p, m.read(p, q, 1)[0]) == pytest.approx(-1j * tau)
        actual = imp.record(imp.launch(imp.guide.D), 7, 1, 12, 6, contact=phase)
        assert 128 * complex(*actual["response"]) == pytest.approx(
            -8 - 8j - (11 + 1j) * tau
        )
