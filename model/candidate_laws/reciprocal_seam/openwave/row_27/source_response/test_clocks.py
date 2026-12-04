"""Independent checks for the ring-mounted weak-stock clock."""

from fractions import Fraction
from unittest import TestCase

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.clocks import (
    PANEL, RECEIPT, SHOTS, cosine_band, exchange_clock, reduce_rate, run, sample_clock,
)


class ExchangeClockTests(TestCase):
    def test_clock_acquisitions_on_pinned_aperture(self):
        self.assertTrue(matches(RECEIPT, run()))

    def test_explicit_flux_lattice(self):
        # A separate pointer register represents every integer flux and both
        # material orders. The cyclic boundary is outside the occupied pair.
        labels = (5, 4)
        width = 31
        lattice = range(-15, 16)
        swap = np.zeros((2 * width, 2 * width))
        stored = np.diag([f * f / 18 for _ in labels for f in lattice])
        for order, label in enumerate(labels):
            current = CHARGE_THIRDS[labels[1 - order]] - CHARGE_THIRDS[label]
            for i in range(width):
                swap[(1 - order) * width + (i + current) % width, order * width + i] = 1
        np.testing.assert_array_equal(swap @ swap, np.eye(len(swap)))
        for f in (-6, -3, 0, 3, 6):
            slots = [lattice.index(f), width + lattice.index(f + 3)]
            full = (np.eye(len(swap)) - swap) / 2 + stored
            reduced, _ = exchange_clock(*labels, f, Fraction(1, 9))
            np.testing.assert_array_equal(full[np.ix_(slots, slots)], reduced)
            np.testing.assert_array_equal(full[np.ix_(slots, sorted(set(range(len(swap))) - set(slots)))], 0)
            reverse, _ = exchange_clock(*reversed(labels), -f, Fraction(1, 9))
            np.testing.assert_array_equal(reverse, reduced)
            ordinary, _ = exchange_clock(*labels, f, 0)
            np.testing.assert_allclose(expm(-1j * np.pi * ordinary), [[0, 1], [1, 0]], atol=2e-15)

    def test_aliased_lifts_and_irregular_reference(self):
        # cos(theta)=0 admits both pi/2 and 3pi/2 in this band.
        lifts = cosine_band([(0, 5)], 0, 0, 1, 1)
        np.testing.assert_allclose(lifts, [(np.pi/2, np.pi/2), (3*np.pi/2, 3*np.pi/2)])
        rng = np.random.default_rng(411)
        t = PANEL.copy()
        t[1::2] += .11
        t[2::4] -= .015
        reference = sample_clock(rng, t)
        omega = 1.4
        p = 1 - np.sin(omega * t[::2] / 2)**2 / omega**2
        stock = rng.binomial(SHOTS, p)
        lo, hi = reduce_rate(reference, stock)
        self.assertLess(lo, omega)
        self.assertGreater(hi, omega)
        # Replacing the receiver's timestamps by a faster calibrated hand
        # changes the inferred frequency on precisely the same stock counts.
        lo, hi = reduce_rate(sample_clock(rng, t * 1.1), stock)
        self.assertLess(lo, omega / 1.1)
        self.assertGreater(hi, omega / 1.1)
        self.assertLess(hi, omega)
