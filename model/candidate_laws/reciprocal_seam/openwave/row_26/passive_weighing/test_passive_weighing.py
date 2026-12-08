"""Independent evolutions, calibration failures, and ambiguity of a single clock hand."""

from fractions import Fraction as Q
import json
import math
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.passive_weighing import clock, counts, passive


class PassiveWeighingTest(unittest.TestCase):
    def test_complex_sources_and_both_physical_ports(self):
        source = json.loads(passive.SOURCE.read_bytes())
        c = passive.calibration()
        h = np.diag(np.array(source["chamber_twice_diagonal"], dtype=float)/2)
        for i, destinations in enumerate(source["chamber_exchanges"]):
            h[destinations, i] = -.5
        energy, modes = np.linalg.eigh(h)
        rng = np.random.default_rng(26)
        for rank in (1, 2, 4):
            state = rng.normal(size=(4, rank)) + 1j*rng.normal(size=(4, rank))
            state /= np.linalg.norm(state)
            truth = np.trace(state.conj().T@c["material"]@state).real
            prepared = modes[source["opening_indices"]].T@state
            for idx, effects in zip(source["side_indices"], (c["effects"], c["paired_effects"]), strict=True):
                arrivals = []
                for t, effect in zip(c["actions"], effects, strict=True):
                    arrived = modes[idx]@(np.exp(-1j*energy*t)[:, None]*prepared)
                    p = np.linalg.norm(arrived)**2
                    self.assertAlmostEqual(p, np.trace(state.conj().T@effect@state).real, places=11)
                    arrivals.append(p)
                self.assertAlmostEqual(truth, np.dot([1, *arrivals], c["weights"]).real, places=8)

    def test_calibration_rejects_an_uninformative_receiver_or_incomplete_preparations(self):
        dark = {k: {"arrivals": [0]*9, "local": [0]*5} for k in counts.standards()}
        with self.assertRaisesRegex(ValueError, "resolve"):
            counts.fit(dark, 100)
        dark.pop("quadrature_0_1")
        with self.assertRaisesRegex(ValueError, "preparation"):
            counts.fit(dark, 100)
        with self.assertRaisesRegex(ValueError, "validation"):
            counts.certify(dark, [Q(0)]*10, 100, Q(0))
        with self.assertRaisesRegex(ValueError, "binary"):
            counts.decode([True]*9, [Q(0)]*10, 100)
        with self.assertRaisesRegex(ValueError, "allowance"):
            counts.probability_error(100, -Q(1, 100))

    def test_clock_alias_and_unequal_pulses(self):
        rng = np.random.default_rng(33)
        # A small offset is covered anywhere on the long declared branch.
        t = 507
        offset = Q(1, 65536)
        readings = clock.acquire(t-offset, rng)
        self.assertGreaterEqual(clock.action_error(t, readings), offset)
        # Independently integrate the two exact two-level generators with the
        # diagonal energy differences measured at the charged reference link.
        for gain, w2 in ((0, Q(1)), (1, Q(5, 4))):
            h = np.array([[8.5, -.5], [-.5, 8.5+gain/2]])
            e, v = np.linalg.eigh(h)
            state = v@(np.exp(-1j*e*t)*v[0])
            probs, _ = clock.hand_probabilities(t, w2)
            self.assertAlmostEqual(float(probs[0]), abs(state[1])**2, places=11)
            self.assertAlmostEqual(float(probs[1]), abs(state[0]-1j*state[1])**2/2, places=11)
        slipped = clock.acquire(t+Q.from_float(2*math.pi), rng)
        self.assertEqual(clock.phase_errors(t, slipped)[1], [True, False])
        with self.assertRaisesRegex(ValueError, "booked turn"):
            clock.action_error(t, slipped)


if __name__ == "__main__":
    unittest.main()
