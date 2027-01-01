"""Short checks on the two indistinguishable aligned histories at F."""

from pathlib import Path
from runpy import run_path
import unittest

D = run_path(str(Path(__file__).with_name("read.py")))


class FirstCue(unittest.TestCase):
    def test_only_delivered_bits(self):
        # 01leaf, 07four at F=663005. Only 84 groups available for selection.
        aligned = []
        for q, a, b, g, keep in [(1, 0, 2, 82, True), (7, 8, 0, 83, False)]:
            pairs = D["project"](0, 2, q, 0, a, b, g)
            prefix = pairs[:84]
            pages = list(D["dates"](iter(prefix)))
            aligned.append(
                [(v, prefix[j - 1][0], prefix[t - 1][1]) for t, j, v, _ in pages]
            )
            self.assertEqual(pages[-1], (84, 82, 7, keep))
            early = list(D["keep"](iter(pages), 1))
            self.assertEqual(len(early), 6 + keep)
            later = list(D["keep"](D["dates"](iter(pairs)), 1))
            self.assertEqual(later[: len(early)], early)
            self.assertEqual(later[6][0], 84 if keep else 89)
        self.assertEqual(aligned[0], aligned[1])

    def test_control_never_completes(self):
        pairs = D["project"](0, 2, 1, 0, 0, 0, None)
        for i in D["SHARP"]:
            self.assertEqual(
                len(list(D["keep"](D["dates"](pairs), i))), 4 if i == 0 else 6
            )


if __name__ == "__main__":
    unittest.main()
