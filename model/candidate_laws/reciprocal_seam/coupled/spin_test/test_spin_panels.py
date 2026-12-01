import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .__main__ import experiment, published_tables, score_panel
from .polytope import CHSH_SIGNS, select_witness


class SpinPanels(unittest.TestCase):
    def test_published_outcomes_and_dispositions(self):
        run = experiment()
        expected = {
            "level202": [(44731, 9310, 68221, 424.678), (44862, 9443, 67957, 440.454)],
            "level13": [(4731, 969, 7131, 44.959), (4796, 1036, 6999, 44.931)],
        }
        for region, targets in expected.items():
            ledger = run["regions"][region]["observers"]
            for arm, (w, losses, off, logged) in zip(("outward", "corrected"), targets, strict=True):
                result = run["regions"][region]["panels"][arm]
                self.assertEqual((result["wins"], result["losses"], result["off_rectangle"]), (w, losses, off))
                self.assertAlmostEqual(result["log10_e"], logged, places=2)
                self.assertEqual(sum(result["bit_counts"]), ledger["acquired_pairs"])
                self.assertEqual(np.sum(result["axis_counts"]), w + losses + off)
                self.assertTrue(result["reject_zero_message"] and result["inside_native_band"])

    def test_bad_source_cannot_run_a_census(self):
        with TemporaryDirectory() as folder:
            path = Path(folder) / "tables.bin"
            path.write_bytes(b"RSCPv2\0\0" + bytes(400))
            with self.assertRaises(ValueError):
                published_tables(path)

    def test_equal_frequencies_on_every_axis_do_not_reject_locality(self):
        t = 2**-.5
        matrices = np.array([[[t, t, 0], [t, -t, 0], [0, 0, 1]]])
        indices, scores = select_witness(matrices)
        counts = np.full((1, 3, 3, 4), 500, dtype=int)
        fair = score_panel(counts, matrices, indices, scores)
        self.assertFalse(fair["reject_zero_message"] or fair["inside_native_band"])
        self.assertEqual(fair["wins"], fair["losses"])
        # A local deterministic response can win three of four uniformly weighted cells.
        counts.fill(0)
        counts[..., 0] = 2000
        local = score_panel(counts, matrices, indices, scores)
        self.assertLessEqual(local["wins"], 3 * local["losses"])
        self.assertFalse(local["reject_zero_message"])

    def test_off_rectangle_records_do_not_enter_the_bet(self):
        matrices = np.array([np.eye(3)])
        indices, scores = select_witness(matrices)
        counts = np.zeros((1, 3, 3, 4), dtype=int)
        i, j = np.argwhere(CHSH_SIGNS[indices[0]] == 0)[0]
        counts[0, i, j] = [1, 2, 3, 4]
        result = score_panel(counts, matrices, indices, scores)
        self.assertEqual((result["off_rectangle"], result["wins"], result["losses"]), (10, 0, 0))
        self.assertEqual(result["log10_e"], 0)
        counts[0, i, j, 1] = -1
        with self.assertRaises(ValueError):
            score_panel(counts, matrices, indices, scores)
