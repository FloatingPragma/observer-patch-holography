"""Check the slice obstruction without the exact determinant or its derivatives."""

from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import eigh

from ...openwave.row_26 import angular_ranges as raw
from . import slice_check as case
from .test_motion import saved


def test_ideal_forms():
    assert case.report() == saved("slice_check")


def jet(x, factor):
    """Direct calculation on the normalized image, in orthonormal input units."""
    q = np.zeros((5, 5))
    q[1:4, 1:4] = np.eye(3)
    q[0, 4] = q[4, 0] = -0.5
    inverse = np.linalg.inv(factor)
    Q = inverse @ q @ inverse.T
    y, j = raw.point(x, factor)
    assert abs(y @ Q @ y) < 2e-12
    N = np.linalg.norm(Q @ y)
    return j @ j.T, j @ Q @ j.T / N, np.log(N)


def adj(A):
    return np.linalg.det(A) * np.linalg.inv(A)


def residual(factor, K):
    """Solve Gauss at each neighbour, then difference covariantly at the centre."""
    x = raw.spot_metric.CENTRE
    g, h, _ = jet(x, factor)
    d, e = eigh(h, g)

    def metric(z):
        m, r, t = jet(z, factor)
        m, r = e.T @ m @ e, e.T @ r @ e
        S = np.linalg.solve(m, r)
        if K is None:
            ric = 2 * m + np.trace(S) * r - r @ S
            schouten = ric - np.trace(np.linalg.solve(m, ric)) * m / 4
            return m, schouten, t
        C = (K - 1) * np.eye(3) - adj(S)
        b = m @ (np.sqrt(np.linalg.det(C)) * np.linalg.inv(C))
        return m, b, t

    eps = 2e-6
    steps = []
    for row in e.T:
        hi, lo = metric(x + eps * row), metric(x - eps * row)
        steps.append([(s - t) / (2 * eps) for s, t in zip(hi, lo, strict=True)])
    dg, db, a = (np.array(w) for w in zip(*steps, strict=True))
    m, b, _ = metric(x)
    inv = np.linalg.inv(m)
    connection = (dg + dg.transpose(1, 0, 2) - dg.transpose(1, 2, 0)) / 2 @ inv
    corr = connection @ b
    nabla = db - corr - corr.transpose(0, 2, 1)
    obs, expected = [], []
    p = np.prod(d) / d
    ratio = p / (K - 1 - p) if K is not None else None
    for i, j, k in permutations(range(3)):
        obs.append(nabla[k, i, i] - nabla[i, i, k])
        if ratio is None:
            expected.append(2 * a[k] * (p[i] - p[j]))
        else:
            expected.append(2 * b[i, i] * a[k] * (ratio[j] - ratio[i]))
    return np.array(obs), np.array(expected)


def test_from_direct_angles():
    x = raw.spot_metric.CENTRE
    chart = raw.calibration(1 / 3)
    g, h, _ = jet(x, chart)
    d = eigh(h, g, eigvals_only=True)
    record = saved("slice_check")
    for y, (low, high) in zip(d, record["principal_intervals"], strict=True):
        assert float(low) < y < float(high)
    assert abs(6 + 2 * sum(np.prod(d) / d) - 6.06935083056) < 1e-9
    direction = raw.spot_metric.FRAME[0] * 1e-6
    slope = (jet(x + direction, chart)[2] - jet(x - direction, chart)[2]) / 2e-6
    low, high = record["first_d_log_N_interval"]
    assert float(low) < slope < float(high)


@pytest.mark.parametrize("K", [1.1, 2.4, None])
def test_covariant_difference(K):
    obs, expected = residual(raw.calibration(1 / 3), K)
    assert np.linalg.norm(obs) > 1e-4
    np.testing.assert_allclose(obs, expected, rtol=2e-5, atol=1e-6)


def test_round_control():
    # A different set of comparisons on the same quadratic inputs gives
    # a round 3-sphere of radius 1/sqrt(2). Umbilic slices are allowed.
    chart = np.diag(np.sqrt([1, 2, 2, 2, 1]))
    g, h, _ = jet(raw.spot_metric.CENTRE, chart)
    np.testing.assert_allclose(g, h, rtol=0, atol=1e-14)
    for K in (2.4, None):
        obs, _ = residual(chart, K)
        assert np.linalg.norm(obs) < 1e-7


def test_distinct_length_prediction_and_gain_ambiguity():
    # Fresh coordinate calculation in orthonormal launch axes. The two
    # contrast settings bracket the reference. Difference the gain in x.
    x = raw.spot_metric.CENTRE
    lo, ref, hi = [raw.calibration(p) for p in [1 / 6, 1 / 3, 1 / 2]]

    def ratio(y):
        v = raw.spot_metric.feature(y)

        def mean(T):
            return np.linalg.norm(v @ T) ** 2

        return 3 * (mean(hi) - mean(lo)) / mean(ref)

    def estimate(f):
        step = 1e-4
        curvature = (
            2 * sum(f(x + u) + f(x - u) - 2 * f(x) for u in step * np.eye(3)) / step**2
        )
        return -f(x) / 2, curvature

    speed, slope = estimate(ratio)
    assert 0.07825 < speed < 0.07826
    assert 18.1615 < slope < 18.1616
    # A common gain contributes a spatial constant to the fractional slope.
    shifted = estimate(lambda y: ratio(y) + 1)
    np.testing.assert_allclose(shifted, [speed - 0.5, slope], atol=2e-6, rtol=0)
    # A command-dependent gain can mimic the scalar response at a point.
    defect = estimate(lambda y: slope * np.dot(y - x, y - x) / 12)
    np.testing.assert_allclose(defect, [0, slope], atol=2e-6, rtol=0)
