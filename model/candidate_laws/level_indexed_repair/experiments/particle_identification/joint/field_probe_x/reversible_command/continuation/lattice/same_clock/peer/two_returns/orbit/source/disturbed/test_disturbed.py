"""Check both native archives and every admissible short input."""

from itertools import product
from pathlib import Path
from runpy import run_path
import unittest

S = run_path(str(Path(__file__).with_name("single.py")))
B = S["B"]


class Disturbed(unittest.TestCase):
    def test_measured(self):
        self.assertEqual(
            B["check"](),
            dict(
                payments=1240508,
                bills=256,
                dates=128,
                signs=512,
                rejected=120,
                false=40,
                same=32,
                changed=40,
            ),
        )
        self.assertEqual(
            S["audit"](), dict(ambiguous=20, dates=148, asked=26, payments=194981)
        )

    def test_phase(self):
        ref = tuple(map(int, "10010100"))
        for origin in range(8):
            early = ref[origin:] + ref[:origin]
            data = S["table"](early)
            index, slow, _ = data
            for counts, possible in index.items():
                for phase in possible:
                    seen = []

                    def answer(j):
                        seen.append(j)
                        return slow[phase][j]

                    self.assertEqual(S["identify"](data, counts, answer), phase)
                    self.assertLessEqual(len(seen), 1)
            decoded = B["decoder"](early)
            for a, fast in product(range(8), product((0, 1), repeat=3)):

                def cost(offset, start):
                    total = [start]
                    for j, b in enumerate(fast):
                        total.append(total[-1] + 2 - b - early[(36 + j + offset) % 8])
                    return total

                self.assertEqual(decoded[B["signal"](cost(a, 50), cost(a + 4, 63))], a)


if __name__ == "__main__":
    unittest.main()
