"""Independent shooting on a vacuum patch. No interval is a measured v4 time."""

from itertools import product
from math import asin, atanh, exp, log, sqrt

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from ..row_26 import annular_light as ann
from ..row_26 import compact_current as pulse

U, V, LAM = 0.25, 0.50, 1 / 16


def test_entire_box_in_diamond_and_outside_pulse():
    # m ± r increase in τ and have opposite monotonicities in areal radius.
    for u, v, start, end in [(U, V, -0.20, 0.13), (ann.U, ann.V, -0.20, 0.20)]:
        for x, tau in product((u, v), (start, end)):
            lo, hi = (pulse.M0 * exp(tau + sign * atanh(x)) for sign in (-1, 1))
            assert 0.01 < lo < pulse.M0 - max(pulse.WIDTHS)
            assert pulse.M0 + max(pulse.WIDTHS) < hi < 0.99
    # The larger late-time claim would exceed this comparison's field domain.
    assert pulse.M0 * exp(0.20 + atanh(V)) > 0.99
    assert abs(ann.EMISSION) < 0.20
    assert (
        ann.EMISSION + 2 * (atanh(ann.V) - atanh(ann.U)) / sqrt(1 - ann.SINE**2) < 0.20
    )


def ray(h, delta):
    """Hold angular separation, solve for launch sine directly in areal radius."""

    def f(r):
        return 1 - h * U / r - (LAM + delta) * (r / U) ** 2

    # Blank angle from the elementary null integral in U/r.
    phi = asin(4 / sqrt(61)) - asin(2 / sqrt(61))

    def orbit(b):
        return quad(lambda r: b / (r**2 * sqrt(1 - b**2 * f(r) / r**2)), U, V)[0]

    impact = brentq(lambda b: orbit(b) - phi, 0.1, 0.15, xtol=1e-15)
    launch = impact * sqrt(f(U)) / U
    arrival = impact * sqrt(f(V)) / V
    duration = quad(lambda r: 1 / (f(r) * sqrt(1 - impact**2 * f(r) / r**2)), U, V)[0]
    ratio = sqrt(f(V) / f(U))
    assert V * arrival == pytest.approx(U * launch * ratio, abs=1e-14)
    return launch, ratio, phi + asin(arrival) - asin(launch), duration


def test_two_tags_and_both_orientations():
    t = atanh(sqrt(19 / 80)) - atanh(sqrt(3) / 8)
    assert ray(0, 0)[3] == pytest.approx(t, abs=2e-14)
    eps = 1e-4
    a, b = 1 - LAM, 1 - 4 * LAM
    assert (a + 2 * eps) / 0.501**2 + 2 * eps < 4 * a
    assert (a - 2 * eps) / 0.499**2 - 2 * eps > 4 * a
    gain = (0.501 / 0.50) ** 2 * (1 + 5 * eps / b) / (1 - 2 * eps / a)
    bound = t * sqrt(0.75 / (1 - gain / 4)) / (1 - 5 * eps / b)
    assert gain < 1.005 and bound < 0.314
    gap = 0.005 / sqrt(1 - 2 * eps / a)
    assert -0.195 + gap + bound < 0.13
    assert 0.125 - gap - bound > -0.20
    for h, dl in product((-eps, 0, eps), repeat=2):
        s, _, _, flight = ray(h, dl)
        assert 0.499 < s < 0.501 and flight < bound


def test_contrast_cancels_curvature_drift():
    p = 0.4673464501014971
    for dh, dl in [(1, 0), (0, 1), (1, 3 / 32), (1, -1)]:
        e = 1e-5
        a, b = ray(e * dh, e * dl), ray(-e * dh, -e * dl)
        aim = -log(a[0] / b[0]) / (2 * e)
        spacing = log(a[1] / b[1]) / (2 * e)
        bend = (a[2] - b[2]) / (2 * e)
        assert aim == pytest.approx(p * dh + 0.4 * dl, abs=1e-8)
        assert spacing == pytest.approx(dh / 5 - 32 * dl / 15, abs=1e-8)
        assert aim + 3 * spacing / 16 == pytest.approx((p + 3 / 80) * dh, abs=1e-8)
        assert bend == pytest.approx(
            (1 / sqrt(3) - 1 / sqrt(19)) * aim + spacing / sqrt(19), abs=1e-8
        )
