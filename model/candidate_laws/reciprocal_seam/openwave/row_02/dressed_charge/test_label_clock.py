"""Cross-check the delayed signed readers against independent quadrature propagation."""

from fractions import Fraction
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import label_clock as clock
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.test_path_clock import (
    field_kernel,
)


class LabelClock(unittest.TestCase):
    def test_quadratures_and_cables(self):
        _, _, fields, c, ops, delivery, (x, y), _ = clock.source()
        for stage, f in zip(("source", "receiver"), fields.reshape(2, 3, -1), strict=True):
            ground, a, theta = clock.spectrum(c, f)
            # Direct electric and magnetic evolution, including a common blank in slot zero.
            raw = field_kernel(c, np.vstack((np.zeros(c.shape[0]), f)))[::5, ::5]
            matched, gram = clock.wait(ground, a, theta, 2)
            clock.reg.check(matched, raw[0, 1:])
            clock.reg.check(gram, raw[1:, 1:].T)
            table = clock.joint(ops, delivery, gram, stage)
            for u in clock.reg.CABLES:
                for v in clock.reg.CABLES:
                    _, _, recovered = clock.reg.recover(x[list(u)], y[list(v)], table[np.ix_(u, v)])
                    clock.reg.check(3*recovered, clock.transition(gram))

    def test_spectrum_and_changed_law(self):
        _, _, fields, c, *_ = clock.source()
        offsets = (("137/630", "263/630", "22/45"), ("319/1260", "125/252", "499/1260"))
        for fractions, f in zip(offsets, fields.reshape(2, 3, -1), strict=True):
            g, a, t = clock.spectrum(c, f)
            clock.reg.check(g, [float(Fraction(v)) for v in fractions])
            clock.reg.check(2*np.cos(t), [13/9, 11/9])
            self.assertTrue(all(np.linalg.norm(a[i]-a[j]) > 0 for i in range(3) for j in range(i)))
            # The sharp one-step control drops the electric variance, retaining the phases.
            sharp = np.exp(-1j*np.sum(f**2, axis=1)/108)
            limit = clock.transition(np.outer(sharp, sharp.conj()))
            _, first = clock.wait(g, a, t, 1)
            self.assertGreater(limit[0, 0]-clock.transition(first)[0, 0], .03)
            _, forward = clock.wait(g, a, t, 36)
            _, reverse = clock.wait(g, a, t, -36)
            clock.reg.check(clock.transition(forward), clock.transition(reverse).T)
            self.assertGreater(abs(clock.transition(forward)[0, 1]-clock.transition(reverse)[0, 1]), .45)

    def test_seeded_experiment(self):
        result = clock.report()
        for name, station in result["stations"].items():
            data = station["panels"]
            self.assertEqual(len(set(station["mean_energy_by_tag"])), 1)
            survival = .960423008539 if name == "source" else .950704534833
            self.assertAlmostEqual(data["1"]["conditional"][0][0], survival, places=10)
            link = station["common_link"]
            self.assertLess(survival, link["survival_ceiling"])
            self.assertLess(survival, link["binary_survival_upper"])
            self.assertLess(link["binary_survival_upper"], data["0"]["shifts"][0]["interval"][0])
            for panel in data.values():
                conditional = np.array(panel["conditional"])
                # The CLI rounds each of the three entries to twelve places.
                np.testing.assert_allclose(conditional.sum(axis=1), 1., atol=2e-12, rtol=0)
                self.assertEqual(np.sum(panel["raw_joint_counts"]), clock.SHOTS)
                for k, score in enumerate(panel["shifts"]):
                    low, high = score["interval"]
                    self.assertTrue(low <= conditional[0, k] <= high)
                matched = np.array(panel["matched_by_tag"])
                clock.reg.check(matched, np.tile(matched[0], (3, 1)))
                error = abs(matched-panel["estimated_quadratures"])
                self.assertLess(error.max(), result["quadrature_radius"])


if __name__ == "__main__":
    unittest.main()
