"""Independent checks on the alternatives that the charged-shell measurements distinguish."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parent
read = SimpleNamespace(**run_path(str(ROOT / "headline.py")))


class AngularRecords(unittest.TestCase):
    def test_arbitrary_legal_word_and_impossible_finite_uniformity(self):
        r = json.loads((ROOT / "results.json").read_bytes())
        w = list(map(Fraction, r["checkpoint"][-3]["amplitudes"]))
        self.assertEqual(r["checkpoint"][-3]["visits"], 360)
        h = sum(x * x for x in w)
        for a, b in [tuple(e) for e in r["edges"][::3]] * 7:
            w[a] = w[b] = (w[a] + w[b]) / 2
            self.assertEqual(sum(w), 1)
            self.assertTrue(all(x.denominator.bit_count() == 1 for x in w))
            self.assertNotEqual(w, [Fraction(1, 12)] * 12)
            self.assertGreaterEqual(sum(x * x for x in w), Fraction(1, 12))
        self.assertLessEqual((h - sum(x * x for x in w)) / h, 1 - Fraction(1, 12) / h)

    def test_all_radial_outcome_probabilities_and_tangent(self):
        r = json.loads((ROOT / "results.json").read_bytes())
        _, _, axes = read.predict_geometry(r)
        z = r["axes"][0]
        transverse = []
        for p, local in enumerate(axes):
            ray = r["axes"][p]
            for i, axis in enumerate(local[:2]):
                rr, remote = read.terminal_laws("free", 1 / 12, 1, ray, z, axis, p)
                ss, control = read.terminal_laws("dipole", 1 / 12, 1, ray, z, axis, p)
                if i == 0:
                    self.assertLess(
                        max(abs(a - b) for a, b in zip(rr, ss, strict=True)), 2e-13
                    )
                    # The tracial transducer has extra replica flags. Compare its final radial dial only.
                    self.assertLess(
                        max(
                            abs(sum(remote[m::3]) - sum(control[m::3]))
                            for m in range(3)
                        ),
                        2e-13,
                    )
                else:
                    transverse.append((rr[0] - rr[2]) - (ss[0] - ss[2]))
        self.assertGreater(max(transverse), 0.1)

    def test_total_preserving_archive_mutation(self):
        # An individual directional claim must fail when its prepared hands are swapped.
        r = json.loads((ROOT / "results.json").read_bytes())
        banks = json.loads(gzip.decompress((ROOT / "counts.json.gz").read_bytes()))
        key = "651521/free/1/1/1/local"
        original, hits = banks[key]
        hits[0], hits[2] = hits[2], hits[0]
        self.assertEqual(sum(hits), original[-1])
        with self.assertRaisesRegex(ValueError, "outside simultaneous count bounds"):
            read.verify(r, banks)


if __name__ == "__main__":
    unittest.main()
