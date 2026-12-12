"""Check the intended domain and falsification controls."""

from fractions import Fraction as F
import json
import unittest

from . import check


class Shell(unittest.TestCase):
    def setUp(self):
        self.d = json.loads(check.SOURCE.read_bytes())

    def test_receipt(self):
        self.assertEqual(
            json.loads((check.HERE / "comparison.json").read_bytes()), check.run()
        )

    def test_null_duty(self):
        self.d["oriented_nested_apertures"][1]["radar"][1]["home_host_read"] -= 1
        with self.assertRaises(AssertionError):
            check.read(self.d)

    def test_false_echo(self):
        self.d["oriented_nested_apertures"][2]["radar"][0]["remote_field_stamp"] += 1
        with self.assertRaises(AssertionError):
            check.read(self.d)

    def test_known_unit_horizon(self):
        # A synthetic, equally spaced set entirely inside a unit horizon.
        values = check.shares(0, F(1), F(1, 4), F(1, 3))
        boxes = [(s - F(1, 10**8), s + F(1, 10**8)) for s in values]
        self.assertLess(min(map(F, check.margin(boxes)["endpoint_margins"])), 0)


if __name__ == "__main__":
    unittest.main()
