"""Prompt response and the monotone common metric on the registered contacts."""

import json
from fractions import Fraction
from itertools import pairwise

from . import arrival, prompt


def test_earliest():
    data = json.loads(prompt.OUT.read_bytes())
    assert data == prompt.run()
    clocks = json.loads(arrival.OUT.read_bytes())
    for path in ("guide", "fork"):
        records = data[path]
        for d, row in enumerate(records, 1):
            assert row["range"] == row["source_writes"] == d
            assert Fraction(row["prompt_probability"]) == Fraction(1, 4**d)
            counts = row["survivors"]
            assert len(counts) == 2 * d + 1 and counts[-1] > 0
            assert all(y <= x for x, y in pairwise(counts))
        a, b, c, e = [row["source_writes"] for row in records[:4]]
        assert Fraction(b - a, e - c) == 1
        # Simultaneous clock bands before squaring. The blank factor cancels.
        t2, t3 = [
            Fraction(row["marked"]["ticks"], arrival.TRIALS)
            for row in clocks[path]["stations"][1:3]
        ]
        eps = Fraction(1, 200)
        assert ((t3 - eps) / (t2 + eps)) ** 2 > Fraction(21, 20)
