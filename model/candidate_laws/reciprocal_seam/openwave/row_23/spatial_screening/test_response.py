"""Detect mistaken direction, boundary, illumination, and frozen-target readings."""

import json
import unittest

import numpy as np

from .compare import HERE, decode, modes, transfer
from .measure import MASK


class TestSpatial(unittest.TestCase):
    def test_receipt(self):
        source = json.loads((HERE / "records.json").read_text())
        self.assertEqual(
            decode(source), json.loads((HERE / "comparison.json").read_text())
        )

    def test_controls(self):
        for b in (-1, 0, 1):
            blank = {j: MASK.astype(float) for j in (-1, 0, 1)}
            C = transfer(blank, b)
            np.testing.assert_array_equal(C, np.eye(10))
            np.testing.assert_allclose(modes(C)[:, 1], 1)
            # Reverse just the six-link held route. It cannot affect the prediction.
            blank[b][4] *= -1
            np.testing.assert_array_equal(transfer(blank, b), C)
            self.assertEqual(abs(MASK @ C.T - blank[b]).max(), 2)

    def test_azimuth(self):
        # A rotated source and detector must give the same two-quadrature reading.
        C = np.diag(np.arange(10) ** 2)
        np.testing.assert_allclose(modes(C), modes(np.roll(C, (3, 3), axis=(0, 1))))
        # Equal projected coefficients are compatible with strong mode mixing.
        np.testing.assert_allclose(modes(C)[:, 1], 28.5)
        self.assertTrue((modes(C)[:, 2] > 10).all())
