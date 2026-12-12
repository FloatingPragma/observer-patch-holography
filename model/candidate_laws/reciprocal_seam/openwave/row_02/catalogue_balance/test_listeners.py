"""Independent first-step calculation and control checks on the stored records."""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
from unittest import TestCase

HERE = Path(__file__).resolve().parent
SPEC = spec_from_file_location("ow02_listeners", HERE / "listeners.py")
study = module_from_spec(SPEC)
SPEC.loader.exec_module(study)
RECEIPT = json.loads((HERE / "listeners.json").read_text())
ARMS = RECEIPT["arms"]


class TestListeners(TestCase):
    def test_sites_and_opening(self):
        route = json.loads((HERE / "route.json").read_bytes())
        self.assertEqual(RECEIPT["manifest"], route["manifest"])
        lead = next(x for x in route["selected"] if x["id"] == RECEIPT["lead"])
        taps = RECEIPT["listeners"]
        owners = {p[k][0] for p in taps for k in ("first", "peer")}
        self.assertEqual(len(owners), 8)
        self.assertTrue(owners.isdisjoint(lead["offsets"]))
        self.assertEqual(study.recover(ARMS["park"]["increments"])[0], lead["birthThirds"])
        self.assertEqual(study.recover(ARMS["one"]["increments"])[1], lead["firstOut"])
        with self.assertRaisesRegex(ValueError, "Digest"):
            study.checked(b"wrong block", study.INDEX)

    def test_first_step(self):
        # Signed changes of charge at H, B, C relative to each opening.
        # Invert by the three cuts. Read the first step from face turns.
        for name, (held, middle, far) in {
            "park": (0, 0, 0), "upper": (-3, 0, 0), "one": (0, -3, 0),
            "two": (0, 0, -3), "reversed": (0, 0, -3), "double": (0, 0, -3)
        }.items():
            x, y, z = -held, -middle-far, -far
            row = ARMS[name]
            self.assertEqual(row["writes"], [x, y, z])
            turns = [(-x, 0), (x-y, 0), (-z, 0), (y+z, 0)]
            for tap, (left, right), measured in zip(
                RECEIPT["listeners"], turns, row["increments"], strict=True
            ):
                a, b = tap["corners"]
                predicted = Fraction(2, 3) * (Fraction(right, b) - Fraction(left, a))
                self.assertEqual(predicted, Fraction(measured))
            self.assertEqual(study.recover(row["increments"]), row["writes"])
            self.assertIsNone(row["restEnergy"])

    def test_three_rivals(self):
        cases = [ARMS[k] for k in ("two", "reversed", "double")]
        self.assertEqual(len({tuple(c["increments"]) for c in cases}), 1)
        self.assertEqual([c["tags"] for c in cases], [1, 2, 0])
        self.assertEqual([c["probes"] for c in cases], [[0, 3], [3, 3], [0, None]])
        self.assertEqual([c["farGuard"] for c in cases], ["quiet", "quiet", "strict"])

    def test_reversed_held_listener_fails(self):
        a, b, c, d = map(Fraction, ARMS["two"]["increments"])
        with self.assertRaisesRegex(ValueError, "Fourth listener"):
            study.recover([a, b, c, -d])
