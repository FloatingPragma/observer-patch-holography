"""Evaluate the pulse with both faces, then with oscillator displacements."""

from fractions import Fraction as F
from math import cos, exp, sqrt
import unittest

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source, native_arm, neutral_clock, optical_return as pulse,
)
from model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step.forced_step import face_step


def both_faces(chart, delay, direction, tag):
    read, write = face_step(chart)
    path, arms = source.source()
    word = source.preparation(path, arms)
    word.update(dict.fromkeys(path, source.U))
    a, b, c = path[32:35]
    word[a] = tag
    if tag == 6:
        word[path[0]] = 0

    def minimum():
        tree = source.field(source.links(path, arms), word)
        tree.update({(j, i): -v for (i, j), v in tree.items()})
        base = [F(tree.get(edge, 0)) for edge in chart.seams]
        rim = chart.curl[chart.areas.index(1)]
        correction = sum(base[i]*s for i, s in rim.items())/len(rim)
        for i, s in rim.items():
            base[i] -= s*correction
        return base

    e, magnetic = minimum(), [F(0), F(0)]

    def move(left, right):
        old = chart.reading(e, left, right)
        term = swap_term(word[left], word[right], old)
        word[left], word[right] = term.left, term.right
        i = chart.index[tuple(sorted((left, right)))]
        e[i] = term.flux if left < right else -term.flux

    def step():
        for j, pulls in enumerate(read):
            magnetic[j] -= sum(w*e[i] for i, w in pulls.items())
        for j, updates in enumerate(write):
            for i, weight in updates.items():
                e[i] += weight*magnetic[j]
        if chart.divergence(e) != {i: CHARGE_THIRDS[stock] for i, stock in word.items()}:
            raise ValueError("A free step lost a charge")

    move(a, b)
    for _ in range(delay):
        step()
    if direction:
        move(b, a if direction < 0 else c)
    ref = chart.reading(minimum(), b, c)
    values = []
    for _ in range(3):
        step()
        values.append(-chart.reading(e, c, b)-ref)
    return ref, tuple(values)


class OpticalReturnTest(unittest.TestCase):
    def test_strict_and_double_loading_use_only_bridges(self):
        chart = neutral_clock.optical_chart("hexagon")
        path, arms = source.source()
        incoming = source.preparation(path, arms)
        a, b = path[:2]
        self.assertEqual((incoming[a], incoming[b]), (0, 6))
        for tag in (source.L, 6):
            word = incoming.copy()
            if tag == source.L:
                # The alternate entrance order reaches this one by a swap.
                term = next(x for x in repair_terms(0, 6) if x.right == source.L)
                word[a], word[b] = term.left, term.right
            for j in range(32):
                i, k = path[j:j+2]
                self.assertTrue(chart.bridge(chart.index[tuple(sorted((i, k)))]))
                if j:
                    term = swap_term(word[i], word[k])
                    self.assertEqual(term.flux, 3)
                    word[i], word[k] = term.left, term.right
            self.assertEqual(word[pulse.A], tag)
            self.assertEqual(word[a], source.U if tag == source.L else 0)

    def test_two_face_readout_and_alternative_load(self):
        chart = neutral_clock.optical_chart("hexagon")
        for delay, direction in pulse.CASES:
            for tag in (source.L, 6):
                quiet, = repair_terms(tag, source.U)
                self.assertIsNone(quiet.collar)
                self.assertEqual(CHARGE_THIRDS[tag], -3)
                actual = both_faces(chart, delay, direction, tag)
                self.assertEqual(actual, pulse.pulse(delay, direction, tag))
                _, (x, y, z) = actual
                energy, radius, expected = pulse.readout(x, y)
                self.assertEqual(z, expected)
                self.assertEqual(radius, 0)
                amount = (2+2*direction*cos(delay*pulse.THETA)) if direction else 1
                self.assertAlmostEqual(float(energy), amount/24)

    def test_coherent_quadratures(self):
        # Direct Fock-space return, including the calibrated bridge phase.
        n = np.arange(20)
        lower = np.diag(np.sqrt(n[1:]), 1)
        kick = expm((lower.T-lower)/sqrt(24*pulse.OMEGA))
        for delay in (1, 4):
            returned = kick.T @ (np.exp(-1j*delay*(pulse.THETA*n+1/216))*kick[:, 0])
            self.assertAlmostEqual(returned[0], pulse.overlap(delay))
            energy = pulse.readout(*pulse.pulse(delay, -1)[1][:2])[0]
            self.assertAlmostEqual(pulse.OMEGA*(n @ abs(returned)**2), float(energy))
            self.assertAlmostEqual(abs(returned[0]), exp(-float(energy)/(2*pulse.OMEGA)))
        self.assertAlmostEqual(np.angle(pulse.overlap(1)), -1/54)

    def test_energy_bounds(self):
        bounds = pulse.threshold()
        self.assertEqual(bounds["span"], "7/36")
        self.assertGreater(bounds["generator_gap"], .32928)
        self.assertGreater(bounds["quadratic_gap"], 1/24)
        self.assertEqual(pulse.LAMBDA*(1-pulse.A2/4)-F(161, 72)**2, F(5167751, 3771925056))
        for j, s in enumerate(source.PATH):
            energy, _, circulation = pulse.stationary(s)
            self.assertEqual(circulation, -5 if j <= 32 else -2 if j == 33 else 1)
            self.assertEqual(energy, F((394-3*(j % 2))*6-circulation**2, 216))

    def test_change_only_balance_and_retained_light(self):
        trial = pulse.change_control()
        self.assertEqual(trial["minima"], ["473/72", "235/36"])
        self.assertEqual(trial["relaxed_change"], "0")
        self.assertGreater(trial["rotation_change"], .00535)
        # Add each surviving impulse after the corresponding number of turns.
        launch = native_arm.launches()[0]
        alpha = 0j
        for i, (op, _) in enumerate(launch.steps):
            if op:
                a, b, start, end = op
                sign = int((a, b) in pulse.RIM)-int((b, a) in pulse.RIM)
                turns = len(launch.steps)-i+32
                alpha += (end-start)*sign*np.exp(-1j*pulse.THETA*turns)/3
        self.assertAlmostEqual(trial["retained_initial"], abs(alpha)**2/24)
        self.assertAlmostEqual(trial["retained_change"], alpha.real/12)
        self.assertAlmostEqual(trial["retained_change"], .065384947235)

    def test_counted_forecasts(self):
        data = pulse.run()
        intervals = []
        for record in data["trials"]:
            lower, upper = record["interval"]
            intervals.append((lower, upper))
            self.assertTrue(lower < F(record["law"]) < upper)
            self.assertLess(abs(record["held_error"]), (4-pulse.A2)*data["seam_radius"])
            if record["direction"] == -1:
                b = data["complex_radius"]
                self.assertLess(record["visibility"]+b, 1)
                self.assertGreater(record["visibility"]+b, exp(-upper/(2*pulse.OMEGA)))
                self.assertLess(record["visibility"]-b, exp(-lower/(2*pulse.OMEGA)))
                estimate = complex(*(2*np.array(record["sign_counts"])/pulse.COPIES-1))
                self.assertLess(abs(estimate-pulse.overlap(record["delay"])), b)
        ordered = sorted(intervals)
        self.assertTrue(all(x[1] < y[0] for x, y in zip(ordered, ordered[1:])))


if __name__ == "__main__":
    unittest.main()
