"""Independent real quadrature integration, explicit interferometer and count checks."""

from itertools import product
import unittest

import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import tag_recovery as tr


class Recovery(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, _, fields, c, cls.ops, _, cls.prob, _ = tr.clock.source()
        cls.spectrum = tr.clock.spectrum(c, fields)

    def test_gaussian_integral(self):
        # Fold the negative half onto the positive half. Integrate both tails.
        def real_integral(q):
            def term(x):
                centre = min(6., (np.floor(x*8)+.5)/8)
                return np.cos(q*(x-centre))*np.exp(-x*x/2)

            edges = [*np.arange(0., 6.125, .125), np.inf]
            return np.sqrt(2/np.pi)*sum(quad(term, a, b, epsabs=1e-14)[0]
                                        for a, b in zip(edges, edges[1:]))

        q = np.array([-1.85, -.4, 0., .9, 2.])
        tr.reg.check(tr.binned_phase(q), [real_integral(f) for f in q])
        tr.reg.check(tr.WEIGHTS.sum(), 1.)
        self.assertTrue(tr.WEIGHTS.min() > 0)

    def test_complete_frame_and_reference(self):
        # Reference entanglement fidelity for input weights p is p^T K p.
        _, a, theta = self.spectrum
        for n in (0, 1, 4, 36, 73):
            channels = tr.channels(self.spectrum, n)
            for gram in channels.values():
                tr.reg.check(gram, gram.conj().T)
                tr.reg.check(gram.diagonal(), np.ones(6))
                self.assertGreater(np.linalg.eigvalsh(gram)[0], -1e-12)
            loss = tr.loss_bound(a, theta, n)
            self.assertLessEqual(np.max(1-channels["feedback"].real), 2*loss)
            if n:
                self.assertGreater(np.linalg.eigvalsh(channels["passive"])[0], 0.)

    def test_bell_bound(self):
        passive = tr.channels(self.spectrum, 4)["passive"]
        for s, delta in [(slice(3), .035405841), (slice(3, 6), .0274713639)]:
            k = passive[s, s]
            self.assertAlmostEqual(np.linalg.eigvalsh(k)[0], delta, places=9)
            residual = (k-delta*np.eye(3))/(1-delta)
            tr.reg.check(residual.diagonal(), np.ones(3))
            self.assertGreater(np.linalg.eigvalsh(residual)[0], -1e-9)

    def test_interferometer_in_both_arms(self):
        # Apply the shift, a phase and each unresolved Kraus term before undoing the shift.
        tags = tr.clock.TAGS
        shift = np.diag(np.exp(-2j*np.pi*np.arange(3)/3))
        tr.reg.check(shift @ tags, np.roll(tags, -1, axis=1))
        phases = np.array([-.31, .12, 1.])
        plate = tags @ np.diag(np.exp(1j*phases)) @ tags.conj().T
        for gram in tr.channels(self.spectrum, 4).values():
            k = gram[:3, :3]
            values, vectors = np.linalg.eigh(k)
            for axis in (1., -1j):
                raw = np.zeros((2, 3, 3))
                for x, v in zip(values, vectors.T, strict=True):
                    path = np.diag(v) @ plate
                    for i, j in product(range(3), repeat=2):
                        v1 = self.ops[1][j] @ path @ self.ops[0][i]
                        v2 = self.ops[1][j] @ shift.conj().T @ path @ shift @ self.ops[0][i]
                        for index, sign in enumerate((1, -1)):
                            raw[index, i, j] += x*np.linalg.norm(v1+axis*sign*v2)**2/12
                tr.reg.check(raw, tr.joint(self.ops, k, phases, axis))
                _, p = tr.reg.read(self.prob[0])
                signed = 3*np.linalg.solve(p.T, (raw[0]-raw[1]).sum(axis=1))
                tr.reg.check(signed, (axis*np.exp(1j*(np.roll(phases, -1)-phases))).real)

    def test_unknown_channel_motion(self):
        rng = np.random.default_rng(344)
        z = np.diag(tr.reg.W**-tr.reg.IDX)
        # A non-diagonal isometry retains four inaccessible reference outcomes.
        a = rng.normal(size=(12, 3)) + 1j*rng.normal(size=(12, 3))
        paths = np.linalg.qr(a)[0].reshape(4, 3, 3)
        moved = sum(np.linalg.norm(path-np.diag(path.diagonal()))**2 for path in paths)/3
        dark = sum(np.linalg.norm(last @ (path-z.conj().T @ path @ z) @ first)**2
                   for path, first, last in product(paths, *self.ops))/12
        tr.reg.check(4*dark/3, moved)

    def test_counts_and_ambiguity(self):
        result = tr.report()
        for data in result["delays"].values():
            for side in ("source", "receiver"):
                readings = data[side]["readings"]
                self.assertGreater(readings["feedback"]["predicted_retention"], .99973)
                self.assertLess(readings["twice_ground"]["predicted_retention"], .983)
                self.assertAlmostEqual(readings["position_copy"]["predicted_retention"], 1/3)
                for case, panel in readings.items():
                    target = np.array([-1, 0, 1])*np.pi/6 if case == "label_plate" else np.zeros(3)
                    self.assertLess(max(panel["phase_radii"]), .00504)
                    if case == "label_plate":
                        motion = 2*(2-np.sqrt(3))/9
                        self.assertLess(motion, panel["motion_upper"])
                        self.assertLess(abs(motion-panel["motion_estimate"]), 4*tr.EPS/3)
                    else:
                        self.assertEqual(panel["motion_estimate"], 0.)
                        self.assertLess(panel["motion_upper"], 2e-7)
                    self.assertTrue(np.all(abs(panel["phases"]-target) < panel["phase_radii"]))
                    for setting in panel["axes"]:
                        low, high = setting["retention"]["interval"]
                        self.assertLess(low, panel["predicted_retention"])
                        self.assertGreater(high, panel["predicted_retention"])
                        self.assertEqual(np.sum(setting["counts"]), tr.SHOTS)
        counts = np.asarray(setting["counts"])
        pilot = np.asarray(result["pilot_counts"])
        with self.assertRaises(ValueError):
            tr.scores(pilot, counts//2)
        with self.assertRaises(ValueError):
            tr.scores(np.tile([tr.SHOTS//2, tr.SHOTS//2, 0], (2, 1)), counts)


if __name__ == "__main__":
    unittest.main()
