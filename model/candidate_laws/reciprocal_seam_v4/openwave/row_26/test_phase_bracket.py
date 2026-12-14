"""Synthetic single-shell numbers, with no radial or gravitational assumption."""

import numpy as np
import pytest

from . import phase_volume as p

W = np.arccos(np.cos(p.PITCH[:4] / 2) ** 2)
X = (W - W[0]) / (W[-1] - W[0])


@pytest.mark.parametrize(
    "r,a,s",
    [
        (1.0, 0.5, 0.0),  # 40 reference-start Newton steps used to miss this root
        (2.0, 0.8, -0.2),  # lower end close to zero
        (0.7, 0.3, 1.1),  # first ratio requires a positive lower bracket
        (0.05, 1.1, 0.0),
        (1.2, 1.0, 0.0),
    ],
)
def test_brackets_and_hybrid(r, a, s):
    y = a * W + s
    h = r * np.diff(2 * np.arcsin(np.sqrt(2) * np.sin(y / 2)))
    if s == 1.1:
        assert h[1] / h[0] > p._ratios(X, 0, 1)[0]
    for solver in (p._bracket, p.invert):
        actual = solver(W, h)
        np.testing.assert_allclose(actual, [r, a, s], rtol=0, atol=3e-11)
        recovered = actual[0] * p.interval(W, *actual[1:])
        np.testing.assert_allclose(recovered, h, atol=5e-12 * max(h), rtol=0)


def test_ratio_limits_and_order():
    top = np.pi / 2
    for t in (0.2, 0.6, 1.0):
        edge = -np.diff(np.sqrt(1 - t * X))
        np.testing.assert_allclose(p._ratios(X, top, t), edge[1:] / edge[:-1])
        vals = [p._ratios(X, u, t) for u in (0.0, 0.2, 0.8, 1.1, top)]
        assert np.all(np.diff(vals, axis=0) > 0)
    for u in (0.0, 0.1, 1.4, top):
        vals = [p._ratios(X, u, t) for t in (0.0, 0.2, 0.5, 0.9, 1.0)]
        assert np.all(np.diff(vals, axis=0) > 0)


def test_unresolved_data():
    ref = p.interval(W, 1.0, 0.0)
    # Both early-ratio failures and data whose first ratio is valid but
    # whose last interval is incompatible with the calibrated dispersion.
    for h in (np.ones(3), [1.0, 10.0, 1.0], [*ref[:2], 0.01], [1.0, np.nan, 1.0]):
        with pytest.raises(ValueError):
            p.invert(W, h)
