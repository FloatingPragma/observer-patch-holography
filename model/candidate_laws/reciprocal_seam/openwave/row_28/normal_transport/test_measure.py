"""Check both the direct contrast and the geometric inversion on synthetic shells."""

from math import atan, cos, exp, pi, sin, sqrt
import json
import unittest

import numpy as np

from . import measure as m


def chord_readout(q, openings):
    # Independent construction in a unit spatial three-sphere.
    s = sqrt(1 - q * q)
    pole = np.array([0, 0, s, q])
    vectors = []
    for i, angle in enumerate(openings):
        az = 2 * pi * i / 3
        target = np.array(
            [s * sin(angle) * cos(az), s * sin(angle) * sin(az), s * cos(angle), q]
        )
        direction = target - (target @ pole) * pole
        vectors.append(direction / np.linalg.norm(direction))
    return np.array(vectors)


def inverse(gram, angles):
    """Use only for an invertible Gram with entrywise positive inverse."""
    g = np.linalg.inv(gram)
    assert (g > 0).all()

    def test(q):
        t = q * np.tan(np.array(angles) / 2)
        d = t / np.sqrt(1 + t * t)
        return d @ g @ d

    lo, hi = 0.0, 1.0
    if test(hi) < 1:
        return None
    for _ in range(55):
        mid = (lo + hi) / 2
        if test(mid) < 1:
            lo = mid
        else:
            hi = mid
    return hi


class TestDirections(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(m.run(), json.loads((m.HERE / "readings.json").read_text()))
        self.assertLess(2 * 3**1.5 * exp(-9) + 480 * exp(-13), 0.00237)

    def test_counts(self):
        # Cross-check exact Sylvester brackets by SVD of float frequencies.
        panel = m.panels()[0].sum(axis=0)
        f = panel[:, :, 2] / panel[:, :, 0]
        contrasts = (f[::2] - f[1::2])[:, [13, 7, 5]] * [1, -1, 1]
        for triple in [*m.TRIPLES, (0, 3, 4)]:
            sigma = np.linalg.svd(contrasts[list(triple)], compute_uv=False)[-1]
            a, b = m.score(panel, triple)["sigma_min_bin"]
            self.assertTrue(a < sigma <= b)

    def test_chords(self):
        c = 1 / sqrt(5)
        target = (1 + c) * np.eye(3) - c * np.ones((3, 3))
        q = sqrt((1 - 2 * c) / (2 + 2 * c))
        angles = [pi / 2] * 3
        u = chord_readout(q, angles)
        np.testing.assert_allclose(u @ u.T, target, atol=1e-14)
        self.assertAlmostEqual(inverse(target, angles), q)
        self.assertIsNone(inverse(target, [0.1] * 3))
        self.assertEqual(np.linalg.matrix_rank(chord_readout(0, angles)), 2)
        # Unequal openings require all three individual comparisons.
        angles = [1.0, 1.3, 1.6]
        u = chord_readout(0.22, angles)
        self.assertAlmostEqual(inverse(u @ u.T, angles), 0.22)

    def test_positive_hexagon(self):
        vertices = np.array(
            [
                [
                    sqrt(2 / 3) * cos(i * pi / 3),
                    sqrt(2 / 3) * sin(i * pi / 3),
                    1 / sqrt(3),
                ]
                for i in range(6)
            ]
        )
        a, b = [v - v.dot(vertices[0]) * vertices[0] for v in vertices[[1, 5]]]
        interior = np.arccos(a.dot(b) / np.linalg.norm(a) / np.linalg.norm(b))
        self.assertAlmostEqual(interior, 2 * atan(3))
        self.assertGreater(6 * interior - 4 * pi, 0)


if __name__ == "__main__":
    unittest.main()
