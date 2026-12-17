"""Standalone OW-04 checks, including counterexamples on in-memory copies."""

import json
import runpy
import subprocess
import sys
import unittest
from math import hypot, pi, sin
from pathlib import Path

SCRIPT = Path(__file__).resolve().with_name("headline.py")
api = runpy.run_path(str(SCRIPT))


class PairReplay(unittest.TestCase):
    def test_offline(self):
        out = subprocess.check_output(
            [sys.executable, "-B", "-W", "error", str(SCRIPT)]
        )
        result = json.loads(out)
        self.assertEqual(
            out.decode(),
            json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n",
        )
        self.assertEqual(result["per_contrast"], {"1": 146, "3": 60, "4": 146})
        self.assertEqual(
            (result["pairs"], result["held"], result["copied_rejected"]),
            (352, 704, 352),
        )
        self.assertEqual(result["opening_aliases_with_charge"], 19)
        self.assertLess(result["largest_error"], 0.00002528)
        self.assertLess(result["largest_allowance"], 0.00006411)
        self.assertLess(result["largest_law_error"], 0.000000101)
        self.assertGreater(result["minimum_copy_gap"], 0.00349)
        self.assertGreater(result["minimum_wrong_contrast_error_at_two"], 0.00277)

    def test_digest_enforced(self):
        pins = api["PINS"]
        old = pins["pair_sites"]
        try:
            pins["pair_sites"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "digest"):
                api["replay"]()
        finally:
            pins["pair_sites"] = old

    def test_neighbour_alias_and_exit(self):
        sites = api["read"]("pair_sites")
        x, y = sites["homes"][15]
        z = 1511052295
        rows = {r[0]: r for r in sites["rows"]}
        self.assertEqual((x, y), (1511052293, 1511052301))
        self.assertEqual(rows[y][6][8:], rows[z][6][8:])
        self.assertEqual((rows[y][4][4], rows[z][4][4]), (-3, -3))
        sites["homes"][15][1] = z
        with self.assertRaisesRegex(ValueError, "unique partner"):
            api["registrations"](sites)
        sites["homes"][15][1] = y
        # A new single of the same charge as the double opens an additional exit.
        raw = bytearray.fromhex(rows[z][3])
        self.assertEqual(raw[1], 2)
        raw[1] = 1
        rows[z][3] = raw.hex()
        with self.assertRaisesRegex(ValueError, "unique partner"):
            api["registrations"](sites)

    def test_partner_exit(self):
        sites = api["read"]("pair_sites")
        rows = {r[0]: r for r in sites["rows"]}
        by_id = {r[1]: r for r in sites["rows"]}
        # First enrolled exterior double at the partner, now a lower single.
        wall = next(
            by_id[i]
            for _, b in sites["homes"]
            for i, e in zip(rows[b][2], rows[b][4][:3], strict=True)
            if e != -128 and bytes.fromhex(by_id[i][3])[1] == 2
        )
        raw = bytearray.fromhex(wall[3])
        raw[1] = 1
        wall[3] = raw.hex()
        with self.assertRaisesRegex(ValueError, "closed component"):
            api["registrations"](sites)

    def test_unsplit_and_substituted_banks(self):
        for stay_or_swap in (0, 1):
            with self.assertRaisesRegex(ValueError, "first visit"):
                api["forecast"](stay_or_swap, 0)
        cases = api["registrations"](api["read"]("pair_sites"))
        for column, why in ((-1, "copied control"), (-2, "held forecast")):
            windows = api["read"]("pair_window")
            row = windows["samples"][0]
            row[column] = row[-3 - column]
            with self.assertRaisesRegex(ValueError, why):
                api["compare"](cases, windows)

    def test_matrix_and_interruption(self):
        for q in (1, 3, 4):
            g = pi / 4
            r = hypot(g, q * q / 216)

            def hit(n, g=g, r=r):
                return (g * sin(n * r) / r) ** 2

            expected = [hit(n) for n in (1, 2, 103, 257)]
            # Interchanging 1 and 256 gives the same terminal marginal only.
            expected.append(hit(256) + (1 - 2 * hit(256)) * hit(1))
            for p, v in zip(expected, api["native"](q), strict=True):
                self.assertAlmostEqual(p, v, delta=1e-12)
            for n in range(1, 258):
                gaps = [
                    abs(hit(j) - hit(1) - (1 - 2 * hit(1)) * hit(j - 1))
                    for j in (n, n + 1)
                ]
                self.assertGreater(max(gaps), 0.34)


if __name__ == "__main__":
    unittest.main()
