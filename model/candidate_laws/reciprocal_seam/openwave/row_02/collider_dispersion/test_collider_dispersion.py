"""Failure controls for common rest energy and the clock on the exchange ring."""
import math
from pathlib import Path
import tempfile
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_02.collider_dispersion import study


class DispersionControls(unittest.TestCase):
    def test_curvature_ambiguity_on_all_measured_rings(self):
        repeat = math.lcm(*study.LENGTHS)
        self.assertEqual(repeat, 360)
        for n in study.LENGTHS:
            for mode in range(1 - n // 2, n // 2):
                # Integer turns make both the frequency and its derivative vanish exactly.
                self.assertEqual((repeat * mode) % n, 0)

    def test_exact_shell_fixes_mass_and_speed(self):
        # Two clock intervals on a known shell identify its rest energy.
        records = []
        for m in (1, 4):
            p = math.tau * m / 18
            k = math.hypot(3, p) - 3
            records.append(study.Reading("l13", 0, 18, "test", m, (k-1e-10, k+1e-10), (0, 1)))
        lo, hi = study.shell_rest(records)
        self.assertLess(lo, 3)
        self.assertGreater(hi, 3)
        self.assertLess(hi - lo, 1e-4)
        self.assertTrue(math.isinf(study.shell_rest(records[:1])[1]))

    def test_incompatible_clock_intervals_at_one_mode(self):
        a = study.Reading("l13", 1, 24, "test", 2, (0.25, 0.26), (0, 1))
        b = study.Reading("l13", 2, 24, "test", -2, (0.28, 0.29), (0, 1))
        self.assertFalse(study.accepted(study.shell_rest([a, b])))

    def test_ambiguous_phase_and_false_translation(self):
        with self.assertRaisesRegex(ValueError, "unresolved"):
            study.clock_phase([study.NPHASE//2]*2)
        with self.assertRaisesRegex(ValueError, "Translation"):
            study.read(["l13", 1719147, 18, "exchange", -1, 65536, 32768, 0, 0, 0, 0, 0])

    def test_deposited_counts_and_typed_result(self):
        result = study.result()
        self.assertTrue(study.matches(study.HERE / "result.json", result))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "changed.json"
            path.write_text('{"settings": true}', encoding="utf-8")
            self.assertFalse(study.matches(path, {"settings": 1}))
