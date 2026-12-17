"""Independent dyadic replay, terminal counts, analyzer controls and exterior test."""

import json
from fractions import Fraction as F

import numpy as np
import pytest

from . import visit_phase as v
from .test_material_rate import LINKS, ORDER, PAIRS, delivered, turns


@pytest.fixture(scope="module")
def native():
    return v.laws()


def test_independent_pair_counts(native):
    # Independent integer amplitudes from the six named launches. delivered()
    # includes one HY. Each extra turn doubles the amplitude denominator.
    start = delivered()
    pre = {}
    for k in (1, 2, 3, 0):
        x, y = start
        scale = 2 * 4 ** (58 + (k or 4))
        for age in range(4):
            for j in ORDER:
                if j >= 5:
                    a, b = LINKS[j]
                    score = np.array(
                        [
                            [int(i in pair and h not in pair) for pair in PAIRS]
                            for i, h in ((a, b), (b, a))
                        ],
                        dtype=object,
                    )
                    u, t = x, y
                    for n in range(3):
                        raw = score @ (u * u + t * t)
                        for bank, (r, s) in enumerate(((9, 9), (7, 7), (9, 7), (7, 9))):
                            wt = [r, r, 2 * (16 - r), s, s, 2 * (16 - s)]
                            numerator = raw @ wt
                            denominator = 64 * scale * 4**n
                            law = list(numerator / denominator)
                            if n < 2:
                                pre[j, bank, age, k, n] = F(
                                    int(numerator[0] - numerator[1]), denominator
                                )
                            for end in (0, 1):
                                if n - end in (0, 1):
                                    np.testing.assert_allclose(
                                        native[bank, j - 5, age, k, end, n - end],
                                        law,
                                        atol=2e-14,
                                        rtol=0,
                                    )
                        u, t = turns(u, t, [j])
                x, y = turns(x, y, [j])
                scale *= 4
        start = turns(*start, [8])

    # Exact lower bound on the least singular value for the calibration.
    for bank in range(4):
        for j in range(5, 9):
            for age in range(3):
                u, w, h = [
                    [pre[j, bank, age, k, n] - pre[j, bank, age, 3, n] for n in (0, 1)]
                    for k in range(3)
                ]
                if age < 2:
                    if j == 5:
                        assert u[0] * w[1] == u[1] * w[0] and u[0] * h[1] == u[1] * h[0]
                        assert w[0] * h[1] == w[1] * h[0]
                    continue
                c = F(6138, 100000) ** 2
                a = u[0] ** 2 + u[1] ** 2 - c
                d = h[0] ** 2 + h[1] ** 2 - c
                assert a > 0 and a * d > (u[0] * h[0] + u[1] * h[1]) ** 2


def test_first_common_readable_phase(native):
    z = v.signed(native)
    # Before CU at visits 1 and 2 no pair of differences spans the plane.
    for block in z[:, 0, :2, :, 0].reshape(-1, 4, 2):
        assert np.linalg.matrix_rank(block[1:] - block[0], tol=1e-12) < 2
    for means in v.selected(z).reshape(-1, 5, 2, 2):
        f, s, residue = v.decode(means)
        assert s > 0.06138
        np.testing.assert_allclose(f, [[0, 1], [-1, 0]], atol=4e-13, rtol=0)
        np.testing.assert_allclose(residue, 0, atol=4e-13)
        # Non-orthogonal readout and unknown zeros, the same gains on both sides.
        gains = np.array([[0.63, 0.07], [-0.12, 0.29]])
        adjusted = means @ gains.T + np.array([[0.04, -0.08], [0.12, -0.14]])
        fitted, _, err = v.decode(adjusted)
        assert abs(np.trace(fitted)) < 8e-13 and abs(np.linalg.det(fitted) - 1) < 8e-13
        np.testing.assert_allclose(err, 0, atol=8e-13)


def test_copy_and_second_visit(native):
    for control, target in (("copy", [[0, 0], [-1, 0]]), ("double", -np.eye(2))):
        for means in v.signed(v.selected(v.laws(control))).reshape(-1, 5, 2, 2):
            f, _, residue = v.decode(means)
            np.testing.assert_allclose(f, target, atol=4e-13, rtol=0)
            np.testing.assert_allclose(residue, 0, atol=4e-13)
    # An undetected change of the output gain can impersonate any rotation.
    a = 0.3
    fake = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    m = v.signed(v.selected(native))[0, 0]
    m[:, 1] = m[:, 1] @ fake.T
    altered, _, err = v.decode(m)
    assert abs(np.trace(altered) / 2 + np.sin(a)) < 1e-13
    np.testing.assert_allclose(err, 0, atol=5e-14)


def test_uncertainty_and_unseen_turn(native):
    saved = json.loads(v.OUT.read_text())
    new = v.report()
    key = "left_only_and_right_only"
    assert {i: v for i, v in saved.items() if i != key} == {
        i: v for i, v in new.items() if i != key
    }
    truth = v.signed(v.selected(native))
    assert v.ERROR < 0.000098
    for receipt in (saved, new):
        raw = v.counts(receipt)
        assert (raw >= 0).all() and (raw.sum(axis=-1) <= v.N).all()
        observed = v.signed(raw) / v.N
        assert abs(observed - truth).max() <= v.ERROR
    observed = v.signed(v.counts(saved)) / v.N
    assert abs(observed - truth).max() < 0.000032
    for means in observed.reshape(-1, 5, 2, 2):
        f, s, residue = v.decode(means)
        assert s > 0.06137
        assert abs(np.linalg.det(f) - 1) < 0.00052
        assert np.linalg.norm(residue, axis=0).max() < 0.000095
        delta = 4 * v.ERROR * (1 + np.linalg.norm(f, 2)) / (s - 4 * v.ERROR)
        assert np.arcsin(abs(np.trace(f)) / 2 + delta) < 0.013
        for held, err in zip(means[3:], residue.T, strict=True):
            bound = delta * np.linalg.norm(held[0] - means[0, 0]) + 2 * np.sqrt(
                2
            ) * v.ERROR * (1 + np.linalg.norm(f, 2) + delta)
            assert np.linalg.norm(err) < bound
    z = observed[:, :, 3, 1, 0]
    assert 0.01442 < z[0, 3] - z[1, 3] < 0.01443
    assert 0.00535 < z[2, 2] - z[3, 2] < 0.00536


def test_exterior_distinct_radii_and_precision():
    # Three columns 1,1/r,r². Ordered positive radii need not be equally spaced.
    for a, b, c in ((F(2), F(3), F(4)), (F(3, 2), F(5, 2), F(19, 5))):
        det = (1 / b - 1 / a) * (c * c - a * a) - (1 / c - 1 / a) * (b * b - a * a)
        assert det == -(a + b + c) * (b - a) * (c - b) * (c - a) / (a * b * c) < 0
    # Two radii can agree with a common duration change at L=1/37.
    f = lambda r: 1 - F(r * r, 37)
    ratios = [(f(i) - F(1, 2 * i)) / f(i) for i in (2, 3, 4)]
    assert 0 < ratios[0] != ratios[1] == ratios[2] and ratios[1] > 0
    # Without a radial separation calibration arbitrarily close bands hide mass.
    for i in range(4):
        r = 4 + F(i, 10**8)
        assert 0 <= 2 * (1 - 2 / r) - 1 < F(1, 10**8)
