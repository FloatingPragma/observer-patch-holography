"""Which sequences of replies can observer 33 distinguish?"""

import json
import sys
from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "calls.py"))
NAMES = ("D33", "D39")
PERIODS = ((123, 703, 81),) * 2


def policy(name):
    row = C["policy"]("D2")
    row[7] = [int(i not in (1, int(name[1:]), 72)) for i in range(1, 73)]
    return row


def acquire():
    return C["acquire"](NAMES, PERIODS, policy)


def predicted(a, b):
    # 7 starts at its parent. Its next two issues are to the collector.
    denied = Counter((k + 1) // 2 for k in (a, b, 72))
    return b"".join(bytes([1, 0]) + bytes([1, 0, 0]) * denied[k] for k in range(1, 37))


def windows(w, n):
    return Counter((i % 3, (w + w)[i : i + n]) for i in range(81))


def pairs(w):
    w2 = w + w
    return tuple(
        tuple(sum(w[i] * w2[i + lag] for i in range(c, 81, 3)) for c in range(3))
        for lag in range(1, 41)
    )


def mixed(arm, w):
    # One ordinary pair and two three-reply events, all observable at 33.
    rates = tuple(sum(arm[i::3]) for i in range(3))
    assert rates == (18, 19, 11)
    return tuple(
        (
            sum(line),
            *(sum(line[i] * rates[(i + k) % 3] for i in range(3)) for k in (0, 1)),
        )
        for line in pairs(w)
    )


def census(arm, middle):
    assert C["D"][0] == (33, 7, 136) and C["D"][7] == (136, 136, 0)
    tables = Counter()
    ref = C["M"]["law"](
        tuple(F(sum(w), len(w)) for w in (arm, middle, predicted(1, 33)))
    )
    for a, b in combinations(range(1, 72), 2):
        w = predicted(a, b)
        assert len(w) == 81 and sum(w) == 39
        counts = C["totals"]((arm, middle, w))
        n = sum(counts.values())
        assert n == 3876195
        match = all(counts[k] == n * v for k, v in ref.items())
        assert match == (len({(a + 1) // 2 % 3, (b + 1) // 2 % 3, 0}) == 3)
        if match:
            tables[w] += 1
    assert len(tables) == 144 and set(tables.values()) == {4}
    sig = [mixed(arm, w) for w in tables]
    assert len({tuple(row[0] for row in s) for s in sig}) == 30
    assert len({s[:35] for s in sig}) == 141 and len({s[:36] for s in sig}) == 144
    print("2485 schedules, 576 matches, 144 different local words")
    print(
        "classes with pairs, mixed through lag 35, mixed through lag 36:", 30, 141, 144
    )


def check(native=False):
    raw = decompress((HERE / "history.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "174b5ed2c80cacf0f58bfc68aaf19bd2993120f4a2431a8881e84ed83f161e6b"
    )
    if native:
        assert acquire() == raw
    both = []
    for (books, peers, first, _), rows in zip(
        C["SRC"]["captures"](), json.loads(raw), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        assert start[0] == 0 and start[7] == 2
        both.append(
            [
                C["read"](n, p, start, peers, row, policy)
                for n, p, row in zip(NAMES, PERIODS, rows, strict=True)
            ]
        )
    assert len(both) == 2 and both[0] == both[1]
    (arm, middle, x), (arm2, middle2, y) = both[0]
    assert arm == arm2 and middle == middle2
    assert (x, y) == (predicted(1, 33), predicted(1, 39))
    assert x[:39] == y[:39] and x[39] == 0 and y[39] == 1
    assert windows(x, 36) == windows(y, 36) and windows(x, 37) != windows(y, 37)
    assert [sum(t) for t in pairs(x)] == [sum(t) for t in pairs(y)]
    for w, value in [(x, 277), (y, 270)]:
        # Direct count over the two-word period independent of the residue sum.
        triple = sum(arm[i % 123] * w[i % 81] * w[(i + 36) % 81] for i in range(3321))
        assert triple == value and mixed(arm, w)[35][:2] == (17, value)
    print("all 36-turn windows agree, mixed count in 3321 turns", 277, 270)
    census(arm, middle)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--acquire" in sys.argv)
