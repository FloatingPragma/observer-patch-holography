"""Independent local controls for the archived pulse comparison."""

from base64 import b64decode
from fractions import Fraction as F
import json
from struct import iter_unpack
import unittest

from . import meter


class MeterTest(unittest.TestCase):
    def setUp(self):
        data = json.loads((meter.ROW / "carrier_ruler/charts.json").read_text())
        self.chart = list(iter_unpack("<3I", b64decode(data["complete"]["level1"])))
        optical = json.loads((meter.ROW / "optical_area/readings.json").read_text())
        self.survey = optical["electric_readings"]

    def test_reread(self):
        result = meter.run()
        self.assertEqual(result, json.loads(meter.SAVED.read_text()))
        self.assertEqual(result["detector"]["uniform_face_failures"], [4, 5, 6, 7, 11, 19])

    def test_zero_launch(self):
        self.survey["fit_change_in_counter_divisions_seams_by_launch"][16][0] = 0
        with self.assertRaisesRegex(ValueError, "Unresolved"):
            meter.read(self.chart, self.survey)

    def test_held_wrong_face(self):
        launch = self.survey["held_faces"].index(4)
        self.survey["held_change_in_counter_divisions_seams_by_launch"][16][launch] = 0
        with self.assertRaisesRegex(ValueError, "launch 4"):
            meter.read(self.chart, self.survey)

    def test_broken_rotation(self):
        self.chart[37] = self.chart[37][::-1]
        with self.assertRaisesRegex(ValueError, "corner"):
            meter.read(self.chart, self.survey)

    def test_positive_controls(self):
        interval, _ = meter.read(self.chart, self.survey)
        p = F(meter.PIXEL_AREA)
        self.assertTrue(meter.match(interval, F("2.598076"))["exact_unit_tick_can_match"])
        # A different pulse readout could admit either calendar separately.
        for x, key in [("0.176996", "exact_unit_tick_can_match"),
                       ("0.288675", "area_crossing_tick_can_match")]:
            span = F(x) - meter.QUANTUM/2, F(x) + meter.QUANTUM/2
            self.assertTrue(meter.match(span, p)[key])
