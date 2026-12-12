"""Cross-check the colour release, matched pair reading and shutter response."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import cos, hypot, pi, sin, sqrt
import unittest

import numpy as np
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source, neutral_clock as trial,
)
from model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step.forced_step import face_step


class NeutralClockTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = trial.run()

    def test_symmetric_spectators_and_exchange(self):
        # Exhaust the six-site analogue. Compare the full word permutation with
        # its tag-only column for each bond, without assuming free propagation.
        words = sorted(set(permutations((1, 1, 1, 2, 3, 3))))
        space = {word: i for i, word in enumerate(words)}
        lift = np.zeros((len(words), 6))
        for i, word in enumerate(words):
            lift[i, word.index(2)] = 1/sqrt(10)
        np.testing.assert_allclose(lift.T @ lift, np.eye(6))
        for j in range(5):
            out = np.zeros_like(lift)
            for i, word in enumerate(words):
                term = swap_term(*word[j:j+2], flux=7)
                self.assertEqual(term.flux, 7)
                dest = word[:j]+(term.left, term.right)+word[j+2:]
                out[space[dest]] += term.amplitude*lift[i]
            target = lift.copy()
            target[:, [j, j+1]] = target[:, [j+1, j]]
            np.testing.assert_allclose(out, target)
        # One unsymmetrized word is changed even when the tag is far away.
        self.assertNotEqual((1, 3), (swap_term(1, 3).left, swap_term(1, 3).right))

    def test_every_transfer_preserves_gauss(self):
        path, arms = source.source()
        edges = source.links(path, arms)
        word = source.preparation(path, arms)
        word[path[0]], word[path[1]] = source.L, source.U
        original = word.copy()
        field = ElectricField(edges, source.field(edges, word))
        for a, b in list(trial.transfer(path, arms, word)):
            term = swap_term(word[a], word[b], field.read(a, b))
            word[a], word[b] = term.left, term.right
            field.apply_term(a, b, term)
            field.step()
            self.assertEqual(field.divergence(), {i: CHARGE_THIRDS[label] for i, label in word.items()})
        self.assertEqual(Counter(original.values()), Counter(word.values()))
        self.assertEqual([word[j] for j in path], [2]+[1, 3]*32+[1])
        self.assertEqual(sum(field.read(*edge)**2 for edge in edges), 654)
        self.assertEqual(self.data["preparation"]["swaps"], 326)

    def test_neutral_release_and_held_pairs(self):
        d = self.data
        ref, full, half = map(np.array, d["readings"])
        expected = 1-np.cos(pi*np.arange(66)/66)
        np.testing.assert_allclose(ref, expected, atol=d["error"], rtol=0)
        self.assertLess(d["confidence_loss"], .005)
        self.assertTrue(d["neutral_rate"][0] < 1 < d["neutral_rate"][1])
        self.assertTrue(d["inertia"][0] < 1/24 < d["inertia"][1])
        self.assertTrue(.041618 < d["full"]["first"][0] < 1/24 < d["full"]["first"][1] < .041715)
        self.assertIsNotNone(d["full"]["joint"])
        self.assertFalse(d["full"]["missed"])
        self.assertIsNone(d["half"]["joint"])
        for field in ("negative", "missed"):
            self.assertEqual(d["half"][field], list(range(2, 33)))
        for lines, result in ((full, d["full"]), (half, d["half"])):
            moved = trial.compare(lines+17, ref-5, d["error"])
            np.testing.assert_allclose(moved["first"], result["first"])
            self.assertEqual(moved["missed"], result["missed"])
        with self.assertRaises(ValueError):
            trial.compare(ref, ref, d["error"])

    def test_relative_velocity_and_direct_flights(self):
        edges = np.diff(np.eye(66), axis=0)
        neutral = edges.T @ edges/2
        charged = neutral + np.diag((-1.)**np.arange(66))/24
        for row, carrier in zip(self.data["packets"], self.data["carriers"], strict=True):
            q = pi*row["r"]/66
            # Reconstruct the unaligned launch without the carrier routine.
            x = np.arange(66)
            cells = x[16:48]//2-7
            launch = np.zeros(66, complex)
            launch[16:48] = np.sin(pi*cells/17)/sqrt(17) * np.exp(1j*(pi/2+q)*x[16:48])
            for h, name in ((neutral, "neutral_mean"), (charged, "full")):
                out = expm_multiply(-4j*h, launch)
                self.assertAlmostEqual((abs(out)**2-abs(launch)**2) @ x / 4, row[name])
            self.assertLess(abs(row["full"]-row["forecast"]), row["error"])
            self.assertLess(row["error"], .002081)
            self.assertGreater(abs(row["half"]-row["forecast"]), .24)
            # Distinct carrier velocities from a response to a phase shift.
            step = 1e-6
            def energy(p):
                return hypot(1/24, sin(p))

            v = (energy(q+step)-energy(q-step))/(2*step)
            self.assertAlmostEqual(carrier["charge_speed"], v, delta=1e-8)
            self.assertAlmostEqual(carrier["neutral_speed"], cos(q))
            self.assertAlmostEqual(carrier["relative_edge"], 1/24)
            self.assertAlmostEqual(carrier["fixed_speed_edge"], hypot(1/24, sin(q)**2))

    def test_reopening_one_face(self):
        optical = self.data["optical"]
        self.assertEqual(optical["kick_response"],
                         {"tree": "0", "hexagon": "-2560/7677", "full": "-1/3"})
        a, b, c = source.PATH[32:35]
        for setting, sign in optical["kick_response"].items():
            chart = trial.optical_chart(setting)
            read, write = face_step(chart)
            for left, right in ((source.L, source.U), (1, 2)):
                flux = [0]*len(chart.seams)
                flux[chart.index[a, b]] = swap_term(left, right).flux
                initial = chart.divergence(flux)
                for n, m in zip(read, write, strict=True):
                    # Only the initial kick enters the magnetic update.
                    magnetic = -n.get(chart.index[a, b], 0)*swap_term(left, right).flux
                    for i, value in m.items():
                        flux[i] += value*magnetic
                self.assertEqual(chart.divergence(flux), initial)
                self.assertEqual(chart.reading(flux, b, c), Fraction(sign) if left == source.L else 0)
                self.assertEqual(chart.reading(flux, c, b), -chart.reading(flux, b, c))
        chart = trial.optical_chart("hexagon")
        # Independent graph solve for the stationary field, with no cycle input.
        row = {s: i for i, s in enumerate(chart.owners)}
        incidence = np.zeros((len(row), len(chart.seams)))
        for i, (x, y) in enumerate(chart.seams):
            incidence[row[x], i], incidence[row[y], i] = 1, -1
        word = source.preparation(*source.source())
        word.update(dict.fromkeys(source.PATH, source.U))
        rhs = np.array([[CHARGE_THIRDS[word[i]]-3*(i == k) for k in (a, b, c)]
                        for i in chart.owners])
        fields = np.linalg.lstsq(incidence, rhs, rcond=None)[0]
        np.testing.assert_allclose(incidence @ fields, rhs, atol=1e-11, rtol=0)
        works = np.diff((fields**2).sum(axis=0)/36)
        np.testing.assert_allclose(works, [1/72, 7/72], atol=1e-11, rtol=0)
        self.assertEqual(optical["hexagon_work"], ["1/72", "7/72"])


if __name__ == "__main__":
    unittest.main()
