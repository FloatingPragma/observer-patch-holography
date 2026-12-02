"""Regression cases for body identity, reciprocal evidence and the two source protocols."""

import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe import measure
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.experiment import (
    BALANCED_PANELS, PANELS, body_panel, counter_sites, references,
)


class TestBodyMeasurement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = references()
        with np.load(PANELS, allow_pickle=False) as archive:
            cls.rows = archive["rows"]
        with np.load(BALANCED_PANELS, allow_pickle=False) as archive:
            cls.balanced = archive["rows"]

    def test_distant_strict_pair_and_suppression(self):
        graph, reverse = self.base["neighbors"], self.base["reverse"]
        self.assertEqual(self.base["first_receipts"][15, 8] >> 4, 4)
        low = body_panel(self.rows, 8, 15, 0, 2)
        high = body_panel(self.rows, 8, 15, 2, 2)
        self.assertFalse(low.flags.writeable)
        slot = low[0, 3]
        self.assertEqual(graph[15, slot], 13)
        self.assertEqual((low[0, 4 + slot], low[1 + slot, 4 + reverse[15, slot]]), (18, 24))
        self.assertEqual(tuple(high[0, :4]), (2, 2, 0, 255))

    def test_fixed_total_inward_outcome(self):
        counter = counter_sites(self.base)[44]
        self.assertEqual(counter, 8)
        low = body_panel(self.balanced, 44, 15, 0, 2, counter)
        high = body_panel(self.balanced, 44, 15, 2, 2, counter)
        self.assertEqual(low[0, 3], 255)
        end = self.base["neighbors"][15, high[0, 3]]
        lag = self.base["first_receipts"] >> 4
        self.assertEqual((end, lag[15, 44], lag[end, 44], lag[15, counter], lag[end, counter]),
                         (13, 10, 9, 4, 3))

    def test_misaddressed_panels(self):
        for rows, source, body, stock, counter in (
                (self.rows, 8, 8, 0, None), (self.rows, 8, 15, True, None),
                (self.rows, 44, 15, 2, 8), (self.balanced, 44, 15, 2, None),
                (self.balanced, 44, 15, 2, 9), (self.balanced, 44, 8, 2, 8)):
            with self.subTest(source=source, body=body, stock=stock, counter=counter):
                with self.assertRaises(ValueError):
                    body_panel(rows, source, body, 0, stock, counter)

    def test_reader_rejects_partners_forged_contact(self):
        graph, reverse, reference = (self.base[k] for k in ("neighbors", "reverse", "primary_rows"))
        start = reference[:, 0].copy()
        start[[8, 15]] = (0, 2)
        schedule = measure.schedule(graph, reverse, reference)
        stations = np.array([[15, *graph[15]]])
        panel = body_panel(self.rows, 8, 15, 0, 2).copy()
        measure.replay(start[None, :], schedule, stations, panel[None, :, :])
        slot = panel[0, 3]
        panel[1 + slot, 4 + reverse[15, slot]] ^= 1
        with self.assertRaisesRegex(ValueError, "Native local offer differs"):
            measure.replay(start[None, :], schedule, stations, panel[None, :, :])


if __name__ == "__main__":
    unittest.main()
