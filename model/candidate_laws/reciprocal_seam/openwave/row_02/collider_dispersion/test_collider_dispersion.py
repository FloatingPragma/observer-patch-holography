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

    def test_commensurate_clocks_alias_the_common_shell(self):
        exchange = [r for r in study.load() if r.panel == "exchange"]
        report = study.clock_aliases(exchange)
        rows = report["explicit_alias_by_momentum"]
        self.assertEqual([r["short_winding"] for r in rows], [63, 119, 139])
        self.assertEqual([r["settings_inside_all_four_clock_bounds"] for r in rows], [12, 12, 12])
        self.assertEqual([r["settings_inside_current_bounds"] for r in rows], [0, 0, 0])
        self.assertEqual(report["distinct_momentum_magnitudes"], 29)
        self.assertGreater(report["guaranteed_open_frequency_halfwidth"], 0.002)
        self.assertLess(report["largest_measured_p_times_upper_speed"], 4*math.pi)
        for r in exchange:
            k = 1 - math.cos(r.p)
            delta = report["guaranteed_open_frequency_halfwidth"]
            for shifted in (k - delta, k + delta, k + 17 * 8*math.pi):
                self.assertLess(study.clock_residual(r, shifted), study.PHASE_RADIUS)

    def test_wrapped_long_clock_agrees_on_both_sides_of_the_cut(self):
        def hits(k, t):
            return [round(study.NPHASE * (1 + x) / 2)
                    for x in (math.cos(k*t), -math.sin(k*t))]
        for k in (math.pi/4 - 0.002, math.pi/4 + 0.002, 2.0):
            low, high = study.energy_interval(hits(k, 0.25), hits(k, 4))
            self.assertLess(low, k)
            self.assertGreater(high, k)
            self.assertLess(high, k + 8*math.pi)

    def test_deposited_counts_and_typed_result(self):
        result = study.result()
        self.assertTrue(study.matches(study.HERE / "result.json", result))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "changed.json"
            path.write_text('{"settings": true}', encoding="utf-8")
            self.assertFalse(study.matches(path, {"settings": 1}))
