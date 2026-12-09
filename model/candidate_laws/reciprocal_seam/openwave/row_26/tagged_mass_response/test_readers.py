"""Dense propagation, failed clocks, unresolved fringes and held-bank controls."""

from fractions import Fraction as Q
import math
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response import (
    chamber_calibration, finite_balance, ramsey, remote_fringe, source_patch,
)


class RamseyReaderTest(unittest.TestCase):
    def test_all_parities_with_leakage(self):
        source, dest = ramsey.measure.PARTNER, ramsey.measure.BIRTH
        # Two pairs have different spectator words. In the last state the local
        # neutral is elsewhere, so its counts must go into the complement.
        words = [((a, 2, 3, n, 5), ()) for a,n in
                 [(1,source),(1,dest),(6,source),(6,dest),(1,7)]]
        hamiltonian = np.array([
            [76, -.5, -2, 0, -.5], [-.5, 65, 0, -.5, 1],
            [-2, 0, 60, -.5, -.5], [0, -.5, -.5, 78, 0],
            [-.5, 1, -.5, 0, 64],
        ])
        doubled = (2*hamiltonian - 135*np.eye(5)).astype(int)
        def exact_actions(i):
            powers = []
            v = np.eye(5, dtype=int)[:,i]
            for _ in range(ramsey.DEGREE+1):
                powers.append({word: int(n) for word,n in zip(words,v,strict=True) if n})
                v = doubled @ v
            return powers

        t = Q(1,128)
        estimated = ramsey.parity_probabilities(exact_actions(0),exact_actions(1),t,dest)
        for phase in (1, -1):
            psi = expm(-1j*float(t)*hamiltonian) @ (np.array([1,1j*phase,0,0,0])/math.sqrt(2))
            truth = [(abs(psi[0]+s*psi[1])**2 + abs(psi[2]+s*psi[3])**2)/2 for s in (1,-1)]
            truth.append(abs(psi[-1])**2)
            self.assertGreater(truth[-1], 0)
            np.testing.assert_allclose(list(map(float,estimated[phase])), truth, rtol=0, atol=1e-8)

    def test_unequal_pulses_and_complement(self):
        # Analytic two-level source with diagonal detuning -33. Neither action
        # has the nominal value and the second is deliberately not twice the first.
        times = [Q(1,300), Q(1,125)]
        counts = []
        clocks = []
        for t in times:
            pair = []
            for s in (1,-1):
                even = round(ramsey.SHOTS*(1+s*math.sin(float(-33*t)))/2)
                pair.append([even,ramsey.SHOTS-even,0])
            counts.append(pair)
            clock = []
            for n in ramsey.CLOCK_REPEATS:
                moved = round(ramsey.CLOCK_SHOTS*(1+math.sin(float(n*t)))/2)
                clock.append([ramsey.CLOCK_SHOTS-moved,moved])
            clocks.append(clock)
        timed = ramsey.decode_clocks(clocks)
        self.assertTrue(all(lo <= t <= hi for t,(lo,hi) in zip(times,timed,strict=True)))
        lo, hi = ramsey.read_counts(counts,timed)
        self.assertLess(lo,-33)
        self.assertGreater(hi,-33)
        self.assertLess(hi,-17)
        bad_clocks = [[clocks[0][0], clocks[1][1]], clocks[1]]
        with self.assertRaisesRegex(ValueError, "disagree"):
            ramsey.decode_clocks(bad_clocks)
        counts[0][0][0] -= 1
        with self.assertRaisesRegex(ValueError, "complete enrolled cohort"):
            ramsey.read_counts(counts,timed)


class RemoteReaderTest(unittest.TestCase):
    def test_finite_balance_calibration_and_weight_signs(self):
        copies = 2**40
        # Two sharp endpoints and five target probabilities. The anonymous
        # banks are remote arrivals, not direct observations of those weights.
        weights = [Q(1, 4), Q(1, 2), 0, Q(1, 8), Q(3, 8)]
        rates = [Q(1, 16), Q(3, 16), *(Q(1, 16) + w/8 for w in weights)]
        counts = [int(copies*p) for p in rates]
        energy, error = finite_balance.read_energy(counts, copies, Q(1, 4), 0)
        self.assertEqual(energy, Q(309, 4))
        self.assertLess(error, Q(1, 8))
        # A receiver which reports the complementary outcome reverses the
        # calibration contrast while measuring the same original energy.
        complemented = [copies-count for count in counts]
        self.assertEqual(finite_balance.read_energy(complemented, copies, 1, 0),
                         finite_balance.read_energy(counts, copies, 1, 0))
        with self.assertRaisesRegex(ValueError, "resolve the marker"):
            finite_balance.read_energy([counts[0], counts[0], *counts[2:]], copies, Q(1, 4), 0)
        with self.assertRaisesRegex(ValueError, "incompatible"):
            finite_balance.read_energy([*counts[:-1], copies], copies, Q(1, 4), 0)

    def test_chamber_requires_every_original_dressed_word(self):
        graph, variants, receivers = source_patch.load_sources()
        words = list(variants.values())
        positions, field = words[0]
        self.assertTrue(field)
        with self.assertRaisesRegex(ValueError, "original field-dressed"):
            chamber_calibration.sharp_banks(graph, [(positions, ()), *words[1:]], receivers[0])

    def test_matched_and_degenerate_calibration(self):
        copies = 2**40
        # A real equal-population mixture with even parity on seven of eight copies.
        rates = [Q(1,16), Q(3,16), Q(11,64)]
        counts = [int(copies*p) for p in rates]
        weight, energy = remote_fringe.read_energy(counts, copies, Q(1,4), 0, 86)
        self.assertLess(weight[0], Q(7,8))
        self.assertGreater(weight[1], Q(7,8))
        self.assertLess(energy[0], Q(685,8))
        self.assertGreater(energy[1], Q(685,8))
        # Complementing every binary outcome reverses the calibration contrast.
        original = remote_fringe.read_energy(counts, copies, 1, 0, 86)
        complementary = [copies - count for count in counts]
        self.assertEqual(remote_fringe.read_energy(complementary, copies, 1, 0, 86), original)
        with self.assertRaisesRegex(ValueError, "do not resolve"):
            remote_fringe.read_energy([counts[0], counts[0], counts[2]], copies, Q(1,4), 0, 86)
        with self.assertRaisesRegex(ValueError, "outside"):
            remote_fringe.read_energy([*counts[:2], copies//2], copies, Q(1,4), 0, 86)
        with self.assertRaisesRegex(ValueError, "integer counts"):
            remote_fringe.read_energy([*counts[:2], True], copies, Q(1,4), 0, 86)
        for cap, systematic in [(0, 0), (2, 0), (Q(1, 4), -Q(1, 100000))]:
            with self.subTest(cap=cap, systematic=systematic):
                with self.assertRaisesRegex(ValueError, "cap or systematic"):
                    remote_fringe.read_energy(counts, copies, cap, systematic, 86)
