"""Sensitivity, price and selection controls, independent of the steering code."""

import json
from math import cos, sin
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from . import read, pulses
from .lines import certify, UNIT


class TestThreshold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = json.loads(read.OUT.read_bytes())

    def test_counters(self):
        tab = self.table["pointer"]
        for name, direction in [("forward", 1), ("inverse", -1)]:
            for k in ["phase_counters", "accepted_with_tag"]:
                q = pulses.read(tab[name][k], tol=2e-7)
                self.assertAlmostEqual(q, direction * 0.078184672, places=6)
        with self.assertRaises(AssertionError):
            pulses.value(tab["dephased"])
        with self.assertRaises(AssertionError):
            pulses.value([0.0] * 4)

    def test_selected_sign(self):
        for sign in [-1, 0, 1]:
            gap = sign * 0.26
            pointer = [
                pulses.banks(complex(cos(gap * t), sin(gap * t)), 1) for t in range(3)
            ]
            self.assertAlmostEqual(pulses.read(pointer), gap)
            pointer[-1] = pointer[0]
            if sign:
                with self.assertRaises(AssertionError):
                    pulses.read(pointer)

    def test_onsets(self):
        e, q, held = (self.table[k] for k in ("eight", "nine", "ten_contacts"))
        self.assertGreater(q["whole_release"][0], 0)
        self.assertLess(q["weak_only"][1], 0)
        self.assertLess(e["whole_release"][1], 0)
        self.assertLess(held["whole_release"][1], 0)
        self.assertLess(q["whole_release"][1] - UNIT // 2, 0)
        self.assertGreater(
            self.table["uniform"]["minimum_target_difference"], 35 * UNIT // 100
        )
        for data in [e, q, held]:
            self.assertGreater(data["target_release"][0], 0)
        self.assertLessEqual(q["no_electric"][0], 0)
        self.assertGreaterEqual(q["no_electric"][1], 0)

    def test_prices_and_offsets(self):
        tab = self.table
        self.assertEqual(pulses.calibration(), tab["calibration"])
        self.assertEqual(len(tab["calibration"]["matched"]), 5)
        n, p = (tab["nine"][k][0] for k in ("neutral", "positive"))
        nn, pp = (t["target"][0] / UNIT for t in [n, p])
        # Change the charge zero. The measured whole difference is invariant.
        for d in [-1, 1]:
            changed = (nn + 2 * d) - (pp + d)
            self.assertGreater(d * changed, 0)
            self.assertAlmostEqual(changed - (5 / 18 + d), nn - pp - 5 / 18)

    def test_same_target(self):
        neutral = self.table["nine"]["neutral"][0]["charge"]
        self.assertLess(neutral["joint"]["rate"], 0.003)
        self.assertEqual(round(sum(neutral["all"]["shells"]), 9), 0)
        self.assertGreater(neutral["all"]["signed_moment"], 0)
        self.assertLess(neutral["joint"]["signed_moment"], 0)
        self.assertGreater(neutral["joint"]["shells"][-1], 0)

    def test_ratio_certificate(self):
        # A deliberately poor vector spans both signs, whereas the
        # correct Perron vector resolves the actual negative level.
        op = csr_matrix([[54, -108], [-108, 54]])
        self.assertEqual(certify(op, [1, 1]), [-UNIT // 2, -UNIT // 2 + 1])
        a, b = certify(op, [1, 4])
        self.assertLess(a, 0)
        self.assertGreater(b, 0)
        with self.assertRaises(AssertionError):
            certify(op, np.array([-1, 1]))


class TestGroups(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x = json.loads((read.HERE / "blocks.json").read_bytes())
        cls.follow = json.loads((read.HERE / "projection.json").read_bytes())

    def test_partition_controls(self):
        for k in ("stopped", "held_same_windings"):
            for name in ("neutral", "positive"):
                item = self.x[k][name]
                for condition in ("before", "after"):
                    for score in item[condition]["scores"].values():
                        self.assertEqual(score["winners"], 1)
                        self.assertEqual(score["ahead_of_consecutive"], 0)
                sensor = item["return_test"]
                self.assertLess(sensor["other_max"], 0.5)
                self.assertEqual(sum(p == 1 for i, j, p in sensor["odd"]), 9)
                self.assertEqual(item["contrast"]["normalized"], 8)
                self.assertLess(item["contrast"]["raw"], 7)
                self.assertLess(item["contrast"]["with_first_label_record"], 7)
                self.assertEqual(item["contrast"]["with_minority_group_record"], 6)

    def test_signed_profiles(self):
        for k in ("stopped", "held_same_windings"):
            n, p = (self.x[k][s] for s in ("neutral", "positive"))
            self.assertEqual(n["source_groups"], [0, 0, 0])
            self.assertLess(p["after"]["profile"]["groups"][1], 0)
            c = n["after_ends"]
            self.assertGreater(c["triples"][1], 0)
            self.assertAlmostEqual(sum(c["triples"]), 0)
            self.assertGreater(c["enclosed"][0], 0)
            self.assertGreater(c["enclosed"][1], c["enclosed"][0])
            self.assertTrue(
                all(x > y for x, y in zip(c["enclosed"][1:4], c["enclosed"][2:]))
            )
            self.assertEqual(c["enclosed"][-1], 0)
        self.assertGreater(self.x["stopped"]["neutral"]["before_ends"]["triples"][1], 0)
        self.assertLess(
            self.x["held_same_windings"]["neutral"]["before_ends"]["triples"][1], 0
        )
        self.assertLess(
            self.follow["held"]["neutral"]["continuous"][0][2]["groups"][1], 0
        )

    def test_forecast_and_coherence(self):
        for k in ("stopped", "held_same_windings"):
            body = self.x[k]
            pulse = body["transfer"]
            a, b = (body[z]["ground"] for z in ("neutral", "positive"))
            self.assertGreater(a, b)
            self.assertAlmostEqual(a - b, pulse["ideal"]["release"], places=7)
            self.assertAlmostEqual(b - a, pulse["ideal"]["inverse"], places=7)
            self.assertLess(abs(a - b - pulse["512"]["apparent_phase"]), 0.00023)
            self.assertGreater(pulse["512"]["visibility"], 0.99999)
        r = self.follow["station"]["neutral"]
        self.assertLess(r["success"], 2e-8)
        self.assertGreater(r["reveal_first"]["success"], 1e-5)
        self.assertAlmostEqual(r["success"], r["repeat_line"], places=12)

    def test_unfiltered_source(self):
        # Same source phases, but no energy selection. The central
        # three-place cut is not required to have a positive sign.
        from scipy.linalg import expm

        w = np.exp(2j * np.pi / 3)
        h = np.array(self.x["stopped"]["neutral"]["matrix_x54"]) / 54
        for z in (w, w.conjugate()):
            u = np.array([1, z, z**2]) / np.sqrt(3)
            t = 54 * np.pi / np.sqrt(24**2 + 72)
            for wait, expected in [(0, 0), (1, -0.00908906), (t, -1 / 6)]:
                state = expm(-1j * h * wait) @ u
                self.assertAlmostEqual(abs(state[1]) ** 2 - 1 / 3, expected, places=7)
