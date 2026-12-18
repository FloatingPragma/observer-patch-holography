"""Small positive and negative controls for the two record comparisons."""

import numpy as np

from .gain import RADIUS, WINDOWS, boundary_score, infer, matching


def test_boundary_recovers_changed_gain():
    # At the correct ratio the centered residual and its orthogonal partner
    # are perpendicular in this constructed two-reading comparison.
    r = 1.2
    u = np.array([1.0, -1.0])
    v = np.array([500.0, 500.0])
    y = np.stack([np.zeros(2), (u + r * v) / (1 + r * r)])
    z = np.stack([(v - r * u) / (1 + r * r), np.zeros(2)])
    assert abs(boundary_score(y, z, r)) < 1e-10
    assert boundary_score(y, z, 1.0) > 5


def test_matching_uses_disjoint_regular_ends():
    edges = np.array([[0, 1], [1, 2], [1, 3], [2, 4], [3, 4]])
    area = np.array([5 / 6, 1.0, 1.0, 1.0, 1.0])
    np.testing.assert_array_equal(matching(edges, area), [1, 4])


def test_timing_can_prefer_a_tilt():
    t = np.arange(2, 69)
    rate = np.full(len(t), 100.0)
    drift = rate * np.exp((t - 48.5) / RADIUS) / 3
    table = np.stack([t, drift, rate])
    for window in WINDOWS:
        lo, hi = infer(table, window, 1)["interval"]
        assert lo < 1 / 3 < hi
    first, last = [infer(table, w, 0)["interval"] for w in WINDOWS]
    assert first[1] < last[0]
