"""Verify the comparison with the archived sharp-source chamber."""

import json
import unittest
from unittest.mock import Mock, patch

from model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response import (
    chamber_calibration, measure, source_patch,
)


class ChamberArchiveTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = measure.DATA.read_bytes()
        cls.graph, variants, receivers = source_patch.load_sources()
        cls.words = list(variants.values())
        cls.receiver = receivers[0]

    def compare(self, record):
        source = Mock()
        source.read_bytes.return_value = json.dumps(record).encode()
        with patch.object(measure, "DATA", source):
            return chamber_calibration.sharp_banks(self.graph, self.words, self.receiver)

    def test_release_and_camera_custody(self):
        for key in ("run", "release", "manifest_sha256", "camera_sha256"):
            with self.subTest(key=key):
                record = json.loads(self.raw)
                record[key] = "other"
                with self.assertRaisesRegex(ValueError, "release, run, manifest or camera"):
                    self.compare(record)

    def test_complete_integer_bins_at_both_bookings(self):
        for panel_idx, invalid in ((0, -1), (1, 0.5)):
            with self.subTest(panel_idx=panel_idx):
                record = json.loads(self.raw)
                counts = record["variants"]["park"]["chamber"]["measurements"][panel_idx]["endpoint_counts"]
                counts[0] += counts[-1] - invalid
                counts[-1] = invalid
                with self.assertRaisesRegex(ValueError, "nonnegative integer count"):
                    self.compare(record)

    def test_counts_cannot_expand_their_tolerance(self):
        record = json.loads(self.raw)
        counts = record["variants"]["park"]["chamber"]["measurements"][1]["endpoint_counts"]
        counts[0], counts[3] = counts[3], counts[0]
        with self.assertRaisesRegex(ArithmeticError, "exceeds its registered allowance"):
            self.compare(record)
        record["simultaneous_99_halfwidth"] = 1
        with self.assertRaisesRegex(ValueError, "simultaneous count allowance"):
            self.compare(record)

    def test_missing_other_clock_breaks_the_archive_comparison(self):
        record = json.loads(self.raw)
        panels = record["variants"]["park"]["chamber"]["measurements"]
        panels.pop(0)
        with self.assertRaisesRegex(ValueError, "both booked actions"):
            self.compare(record)


if __name__ == "__main__":
    unittest.main()
