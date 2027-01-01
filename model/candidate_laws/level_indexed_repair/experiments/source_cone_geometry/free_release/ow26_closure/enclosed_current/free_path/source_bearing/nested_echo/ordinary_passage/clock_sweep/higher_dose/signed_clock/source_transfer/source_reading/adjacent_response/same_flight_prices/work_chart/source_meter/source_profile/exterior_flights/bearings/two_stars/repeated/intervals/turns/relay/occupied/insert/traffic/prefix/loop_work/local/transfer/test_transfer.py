"""Recheck three observer comparisons and discriminating controls offline."""
from collections import Counter
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))


class Transfer(unittest.TestCase):
    def test_three_reports(self):
        summary = READER["check"]()
        self.assertEqual(summary["direct"]["frozen"], 40)
        self.assertEqual(summary["cross"]["revised"], 32)

    def test_unpaired_populations(self):
        recover = READER["distribution"]
        r = Counter({(239, 240): 3, (239, 241): 5, (239, 242): 1, (240, 242): 4})
        q = Counter({(239, 0): 5, (239, 1): 4, (240, 1): 2, (240, 0): 2})
        self.assertEqual(recover(r, q), {(240, 240): 3, (240, 241): 3,
                                         (241, 241): 2, (241, 242): 3, (242, 242): 2})
        # Compatible r marginals, more two-payment outcomes than extra receipts.
        with self.assertRaises(ValueError):
            recover(Counter({(239, 242): 1}), Counter({(239, 0): 1}))
        with self.assertRaises(ValueError):
            recover(r, q+Counter({(240, 1): 1}))

    def test_origin_shifts(self):
        for shift in (-100, 0, 91):
            for b, c, w in ((9, 16, 0), (9, 14, 1)):
                q = {87: shift, 89: shift+3, 92: shift+b, 94: shift+c}
                self.assertEqual(READER["revised"](q), (11, w))

    def test_later_budget(self):
        payer = run_path(str(HERE / "payer.py"))
        self.assertEqual(payer["check"]()["ties"], 12)
        self.assertEqual(payer["order_check"](), 36)

    def test_other_registration(self):
        self.assertEqual(run_path(str(HERE / "witness.py"))["check"]()[176], 48)

    def test_occupied_blocks(self):
        self.assertEqual(run_path(str(HERE / "routes.py"))["check"]()["double"], 64)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    unittest.main()
