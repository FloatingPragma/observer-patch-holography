"""Test what the extra directions do and cannot do."""

from itertools import product

import numpy as np

from . import sky as s


def test_pilot_averages():
    assert s.check_programs() < 1e-13
    u = s.icosahedron()
    assert u.shape == (12, 3)
    for i, j, k in product(range(6), repeat=3):
        if i + j + k <= 5:
            test = np.prod(u ** np.array([i, j, k]), axis=1).mean()
            expected = 0
            if not (i % 2 or j % 2 or k % 2):
                expected = [1, 1 / 3, 1 / 5][(i + j + k) // 2]
                if sorted([i, j, k]) == [0, 2, 2]:
                    expected = 1 / 15
            assert abs(test - expected) < 2e-14
    # It is not a degree six rule.
    assert abs(np.mean(u[:, 0] ** 6) - 1 / 7) > 0.001


def test_vacuum_control():
    radii = np.array([0.01, 0.28, 0.48, 0.75, 0.8, 0.91])
    np.testing.assert_allclose(
        s.vacuum(radii, s.r.SIX), radii**2 / (48 * (1 + radii) ** 3), atol=1e-15, rtol=0
    )
    assert np.max(abs(s.vacuum(radii, s.icosahedron()))) < 1e-15
