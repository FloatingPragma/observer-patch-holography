"""Check the four gates in PHASE_GUARD.md on both pilot records."""

from bz2 import decompress
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


def check():
    source = run_path(str(Path(__file__).with_name("listener.py")))
    data = source["A"]
    raw = decompress(data["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == source["DIGEST"]
    sink, links, *_ = data["R"]["A"]["load"]()
    total = 0
    for row, (muted, reverse) in zip(
        json.loads(raw), product((False, True), repeat=2), strict=True
    ):
        assert row[:3] == [474962, muted, reverse]
        channels = (4224, 4228)
        slots = {
            u: sorted((v for v in links[u] if v != sink), reverse=reverse)
            for u in channels
        }
        seen = set()
        for budget, arm, posts in row[5]:
            if arm not in ([], [4650]):
                continue
            assert (budget, bool(arm)) not in seen
            seen.add((budget, bool(arm)))
            books = {u: bytes.fromhex(w) for u, w in posts if u in channels}
            for u, payer, blank, loaded in (
                (4224, 4433, (10, 14), (9, 14)),
                (4228, 4437, (9, 18), (10, 14)),
            ):
                pilot = 3 + slots[u].index(4025)
                receiver = 3 + slots[u].index(payer)
                marks = [i for i, x in enumerate(books[u], 1) if x % 8 == pilot]
                assert len(marks) == 20
                if u == 4224 and not arm:
                    gates = [marks[i - 1] for i in (9, 10, 13, 14)]
                    assert gates == [21, 24, 37, 39 + reverse]
                    assert gates[1] - gates[0] >= gates[3] - gates[2]
                for bit, date in zip((64, 128), loaded if arm else blank, strict=True):
                    if bit == 128 and muted:
                        assert not any(x & bit for x in books[u])
                        continue
                    index = source["first"](books, u, receiver, bit)
                    assert source["date"](books, slots, u, index) == date
            total += 1
        assert seen == set(product((60, 72), (False, True)))
    assert total == 16

    # A half-tick phase advance. Price five on the last half-step.
    def calendar(x):
        return x + 4 * max(F(0), min(F(1, 2), x - F(27, 2)))

    assert calendar(14) - calendar(10) == 6
    assert calendar(F(27, 2)) - calendar(F(17, 2)) == 5
    assert calendar(10) - calendar(9) < calendar(14) - calendar(13)
    for h in (-1, 4):
        assert 9 <= 10 + h < 14 + h <= 18
    print(
        "16 records. Blank pilot gates at 21, 24, 37, 39 or 40. Shifted control 6 to 5."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
