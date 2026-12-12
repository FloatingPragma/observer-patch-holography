"""The response reader must reject changed schedules, work and strength certificates."""

from copy import deepcopy
import json
import unittest

from . import bound, decode, read_ramps


class TestResponse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pulsed = json.loads(decode.OUT.read_bytes())
        cls.rising = json.loads((decode.HERE / "ramps.json").read_bytes())

    def test_actual_readings(self):
        harmonic = decode.decode(self.pulsed)
        ramp = read_ramps.decode(self.rising)
        self.assertEqual(len(harmonic["comparisons"]), 24)
        self.assertEqual(len(ramp["comparisons"]), 20)
        self.assertEqual([b["winner"] for b in harmonic["bounds"]], [0.7, 0.4])
        self.assertLess(ramp["maximum_errors"]["two_readers"], 1e-8)

    def test_moved_pulse(self):
        false = deepcopy(self.pulsed)
        false["measurements"][0]["signed_width_hits"][2][4] *= -1
        with self.assertRaises(AssertionError):
            decode.decode(false)

    def test_frozen_profile(self):
        false = deepcopy(self.pulsed)
        for row in false["measurements"]:
            row["odd"] = row["parked"]
        with self.assertRaises(AssertionError):
            decode.decode(false)

    def test_tampered_residual(self):
        witness = bound.vectors(0)
        witness[0][1][bound.SIZE] += 10**6
        with self.assertRaises(AssertionError):
            bound.predict(0, witness)

    def test_same_profile_fails_tag(self):
        false = deepcopy(self.rising)
        first = false["records"][0]
        first["tag_tag_with_final_writer_colour"] = first["parked"]
        with self.assertRaises(AssertionError):
            read_ramps.decode(false)

    def test_bad_reference(self):
        false = deepcopy(self.rising)
        false["terminal_word_and_tag_work_x3"][48][2][0] += 1
        with self.assertRaises(AssertionError):
            read_ramps.decode(false)

    def test_direct_not_dressed(self):
        false = deepcopy(self.rising)
        false["records"][0]["tag_tag_with_final_writer_colour"][1][1] += 10**5
        with self.assertRaises(AssertionError):
            read_ramps.decode(false)

    def test_writer_versus_tag(self):
        false = deepcopy(self.rising)
        false["records"][0]["tag_tag_with_final_writer_colour"][0][2] -= 10**6
        with self.assertRaises(AssertionError):
            read_ramps.decode(false)
