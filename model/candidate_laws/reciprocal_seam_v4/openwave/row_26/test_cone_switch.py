"""Condition on one reported bearing. Check the whole ring, not just the first hit."""

from math import sqrt

import numpy as np

from .shell_cone import ring


def spin_rate(d, x, y):
    # Tilted axis is the pole. Construct the two unit spinors in its frame.
    # The 32-point azimuthal average is exact here (highest frequency d-1).
    phi = np.arange(32) * (2 * np.pi / 32) + 0.127
    a, b = sqrt((1 + x) / 2), sqrt((1 - x) / 2)
    c, h = sqrt((1 + y) / 2), np.exp(1j * phi) * sqrt((1 - y) / 2)
    return d * np.mean(abs(a * h - b * c) ** (2 * (d - 1)))


def test_azimuth_and_uniformity():
    z = 1 / sqrt(3)
    for d in range(1, 5):
        for y in np.linspace(-1, 1, 21):
            for x in (-1, -z, 0, 0.3, z, 1):
                assert abs(ring(d, x, y) - spin_rate(d, x, y)) < 1e-13
            assert abs((ring(d, z, y) + ring(d, -z, y)) / 2 - 1) < 1e-14
    # A change of represented dimension can break even the first coefficient.
    assert abs((spin_rate(5, z, 1) + spin_rate(5, -z, 1)) / 2 - 35 / 36) < 1e-13


def test_forward_only_on_the_actual_classes():
    # With no separate dimension tags, two class means at the near pole alone
    # leave alternative pairs. The opposite pole rejects this one.
    weights = np.array([[1, 2, 3, 4], [1, 4, 3, 0], [1, 0, 0, 0]]) / np.array(
        [[10], [8], [1]]
    )

    def sectors(x, y):
        return weights @ np.array([ring(d, x, y) for d in range(1, 5)])

    u, v = -1, (23 - 3 * sqrt(41)) / 16
    p = (1 - sectors(v, 1)[1]) / (sectors(u, 1)[1] - sectors(v, 1)[1])
    assert 0.208 < p < 0.209

    def mixture(y):
        return p * sectors(u, y) + (1 - p) * sectors(v, y)

    np.testing.assert_allclose(mixture(1), 1, rtol=0, atol=1e-13)
    assert abs(mixture(-1)[1] - 1) > 0.01
