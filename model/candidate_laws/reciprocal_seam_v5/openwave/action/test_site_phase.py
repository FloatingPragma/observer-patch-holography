"""Independent return-flux reconstruction, phase controls and a finite tolerance."""

import json
from itertools import combinations
from math import asin, pi, sqrt

import numpy as np
from flint import arb, ctx

from ....reciprocal_seam.coupled.electric_audit import held_pointers
from . import site_phase as m


def test_detector_and_held_phase():
    saved = json.loads(m.OUT.read_bytes())
    data = m.report()
    for k in data:
        if k == "manifest":
            assert data[k] == saved[k]
        else:
            np.testing.assert_allclose(data[k], saved[k], atol=1e-12, rtol=0)
    assert min(np.ravel(data["visibility"])) > 0.9996
    assert max(abs(np.ravel(data["angular_residuals"]))) < 1e-12
    u, blades = m.optics()
    for e, rows in zip(m.BIAS, data["rates"], strict=True):
        for n, measured in enumerate(rows):
            # Explicitly divide the pointer law into separate return fields.
            z = m.columns(e, n)
            np.testing.assert_allclose((abs(z) ** 2).sum(0), 0.5, atol=1e-13, rtol=0)
            plus = np.zeros((len(u), len(blades)))
            for v in z:
                a = np.mean(abs(v) ** 2)
                if a > 0:
                    plus += a * held_pointers(u * v / sqrt(a), blades)
            np.testing.assert_allclose(
                [plus[t, k] for t, k in m.MENU], measured, atol=1e-13, rtol=0
            )
            check = [np.vdot(z[:, i], z[:, j]) for i, j in combinations((0, 3, 4), 2)]
            np.testing.assert_allclose(m.extract(measured), check, atol=1e-13, rtol=0)
            # An unread charge mark kills the three coherences.
            erased = np.concatenate([z * (m.cell.Q == q) for q in (1, 0, -3)])
            assert np.max(abs(m.extract(m.rates(erased)))) < 1e-13


def control(beta, cancel=False):
    g, chi = m.sharp_calibration()
    q = m.cell.Q
    data = []
    for e in m.BIAS:
        # Arbitrary input origins vary with the electric setting and charge.
        preparation = np.exp(1j * (0.13 * e * q + 0.04 * q**2))
        # A different ongoing phase per charge, shared across settings.
        wait = np.exp(-1j * 0.21 * q)
        scalar = (e - q) ** 2 + e**2 + q**2
        if cancel:
            scalar -= (e - q) ** 2 + e**2
        firing = np.exp(-1j * g * beta * scalar)
        data.append(
            [
                m.rates(m.columns(e, 0) * preparation),
                m.rates(m.columns(e, 1) * preparation * wait * firing),
            ]
        )
    return m.phase(data, g, chi)


def test_residual_slope_and_drift():
    angles = control(0.01)
    np.testing.assert_allclose(
        angles[0], (pi / 4) * 0.01 * np.array([2, 8, 6]), rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(angles[1], 2 * angles[0], rtol=0, atol=1e-12)
    # Adding 4 gives the same arrows. An exterior-only term also masks the effect.
    np.testing.assert_allclose(control(4.01), angles, rtol=0, atol=1e-12)
    assert np.max(abs(control(0.01, True))) < 1e-12


def test_inverse_precision():
    offset, matrix = m.calibration()
    assert offset.shape == (6,)
    inv = np.linalg.inv(matrix)
    assert np.linalg.norm(inv @ matrix - np.eye(6)) < 1e-12
    assert np.linalg.norm(inv, 2) < 1 / 0.0181
    with ctx.workprec(128):
        p, s = [arb(m.base.rate(1, 0, 2, st), 1e-7) for st in (False, True)]
        t = (s - 0.5) / p
        q = (1 + t**2).sqrt()
        g = (q * p.sqrt()).asin() / q
        assert abs(g - arb.pi() / 4) < arb("2e-7")
        assert abs(2 * g * t / 3 - arb(1) / 108) < arb("1.3e-7")
    d = 4 * asin(sqrt(6) * 1e-7 / 0.018 / 0.499) + 2 * asin(
        2 * (4e-7 + 9 * 1.3e-7) / 0.999
    )
    assert d < 0.000116
    assert d / (16 * 0.785) < 0.0000093


def test_reference_assignment_and_blade_gap():
    for e in m.BIAS:
        a = [1] * (-e) + [4] * (2 + e)
        b = {0: [4, 4, 4], -1: [5, 1, 1], -2: [5, 1, 4]}[e]
        assert sum(m.law.Q[j] for j in b) == e
        assert sum(m.law.Q[j] for j in a) == -e
        for i in m.cell.LABELS:
            ref, links = m.cell.reference(i)
            q = m.law.Q[i]
            assert np.array_equal(np.diff([*links, 0]), [m.law.Q[j] for j in ref])
            assert links[0] == q
            for h in (e, e - q):
                assert h + links[0] - e == (q if h == e else 0)
                assert -h + e == (0 if h == e else q)
    z = m.columns(0, 1)
    rival = z * np.exp(-1j * 0.01 * (pi / 4) * (2 * m.cell.Q**2))
    assert abs(m.rates(rival)[0] - m.rates(z)[0]) > 0.014
