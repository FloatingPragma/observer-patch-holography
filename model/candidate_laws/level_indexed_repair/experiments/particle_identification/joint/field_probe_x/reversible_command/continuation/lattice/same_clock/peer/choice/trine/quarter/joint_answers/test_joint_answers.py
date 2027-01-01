"""Full delayed-book replay and adversarial controls."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class JointAnswers(unittest.TestCase):
    def test_tables(self):
        payments, rows = R["check"]()
        self.assertEqual(payments, 15008)
        self.assertEqual(len(rows), 10)
        bad = dict(rows)
        bad["slow3"] = rows["slow2"]
        with self.assertRaises(AssertionError):
            R["certify"](bad)
        with self.assertRaises(AssertionError):
            R["ROBUST"]["check"](bad)

    def test_page_and_control(self):
        dataset = R["SRC"]["archive"](R["HERE"] / "books.json.gz", R["DIGEST"])
        lab = R["SRC"]["A"]["archive"]()[1]
        delayed = dataset[1]
        trial = delayed["trials"]["41"]
        self.assertEqual(trial["page"], [32674311, 1])
        book = bytes.fromhex(trial["after"]["32674306"])
        self.assertEqual(book.hex(), "3c1b383d39")
        self.assertEqual(R["answers"](book), (1, 1))
        with self.assertRaises(ValueError):
            R["answers"](book[:3])
        trial["page"] = [32674306, 1]
        with self.assertRaises(AssertionError):
            R["V"]["verify"](lab, delayed, R["R"])

    def test_one_history(self):
        data = R["SRC"]["archive"](R["HERE"] / "books.json.gz", R["DIGEST"])
        pools = R["pools"]()
        for base, delayed in zip(R["SRC"]["A"]["archive"](), data, strict=True):
            for k, total, both in ((0, 14, 5), (1, 22, 9)):
                row, hist = R["census"](base, delayed, pools[f"slow{k}"])
                self.assertEqual(row[0], -F(1, 2))
                self.assertEqual(hist[1, 1], both)
                self.assertEqual(hist[1, 1] + hist[1, -1], 12)
                self.assertEqual(hist[1, 1] + hist[-1, 1], total)


if __name__ == "__main__":
    unittest.main()
