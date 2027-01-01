"""One full replay and a check that the price decoder really needs the extra bit."""

from pathlib import Path
from runpy import run_path
import unittest


READER = run_path(str(Path(__file__).with_name("read.py")))
B = READER["B"]


class PaymentSource(unittest.TestCase):
    def test_full_replay(self):
        stats, readers = READER["check"]()
        self.assertEqual(
            [station for _, station in readers], [1024, 32674308, 32674308]
        )
        self.assertEqual(stats["payments"], 5615711)
        self.assertEqual(
            (stats["Y"], stats["X"], stats["alias"], stats["T"]), (1024, 64, 24, 64)
        )

    def test_no_setting_input(self):
        # Every possible slow phase and every fast reference, including even shifts.
        for seed in ("10010100", "01001010"):
            slow = tuple(map(int, seed))
            for i in range(4):
                fast = B["shifted"]((1, 1, 1, 0), i)
                for j in range(8):
                    later = B["shifted"](slow, j) * 6
                    prices = tuple(2 - later[t] - fast[t % 4] for t in range(44, 48))
                    options = B["decode"](slow, fast, prices)
                    seen = []

                    def ask(t):
                        seen.append(t)
                        return later[t]

                    self.assertEqual(j, B["resolve"](slow, options, ask))
                    self.assertEqual(len(seen), len(options) - 1)
                    if seen:
                        self.assertIn(seen[0], range(40, 44))
                        self.assertNotEqual(
                            j, B["resolve"](slow, options, lambda t: 1 - later[t])
                        )


if __name__ == "__main__":
    unittest.main()
