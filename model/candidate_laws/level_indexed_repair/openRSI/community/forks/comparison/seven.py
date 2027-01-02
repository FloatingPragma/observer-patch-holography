"""Check the seven closed surveys at the same work determinant at 33."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dense.py"))
R, C = D["R"], D["C"]
NAMES = ("A47", "D47", "F", "G", "H", "I", "J")
DESIGNS = {
    "G": (107, 273, 1, 2),
    "H": (133, 339, 5, 9),
    "I": (263, 669, 5, 13),
    "J": (282, 717, 8, 17),
}
TARGETS = {
    "G": (4244358655, 245948913),
    "H": (25421325755, 1588606469),
    "I": (97516991045, 4768870476),
    "J": (44726847585, 2486890608),
}
DIGEST = "a1ef57c8f3436c5479e98907b02ee0690515706e15f7f389008b699d7a33c2be"


def plan(name):
    p, n, u, v = DESIGNS[name]
    _, rates, rs = D["design"](p, n, u, v)
    c, h = rs[2].numerator, rs[2].denominator
    turns = 7 * (3 * p - n) - 3 * p, u, 3 * c - h

    def pattern(r, t):
        z = int(r * t)
        assert z == r * t and z < 2 * t
        return [
            -(-z * j // (2 * t)) + (-z * (j - 1) // (2 * t))
            for j in range(1, 2 * t + 1)
        ]

    return {u: pattern(r, t) for u, r, t in zip(C["LEAVES"], rates, turns, strict=True)}


def short_intervals(calls):
    # Each selected loss at 37 ends the trial in the same phase on both books.
    doors = [k for k, _, _ in calls]
    assert [doors[j - 1] for j in (4, 13, 22)] == [37] * 3
    for (start, end), expected in zip(
        ((4, 13), (13, 22)), ((2, 1), (1, 2)), strict=True
    ):
        paid = doors[start:end]
        a, b = len(paid), paid.count(33)
        assert (a, b) == (9, 4)
        replies = tuple(b - paid.count(k) for k in (35, 37))
        assert replies == expected and sum(replies) + a == 3 * b
        # Unit price on every local entry and six extra on shared receipts.
        assert 6 * a + 6 * b == 78
        adjustment = replies[0] - F(144, 329) * b
        assert adjustment == F(82 if start == 4 else -247, 329)
        print("I, calls", start, end, "turns", a, b, "external receipts", replies)


def clocks(data):
    # Use rates reconstructed from the work blocks checked against the books.
    rows = []
    for _, K, _ in data:

        def rate(i, j, k):
            return K[i][i] - K[i][j] * K[i][k] / K[j][k]

        left, r, right = rate(0, 1, 2), rate(1, 0, 2), rate(2, 0, 1)
        y, z = rate(3, 1, 4), rate(4, 1, 3)
        assert y == F(144, 329) and 1 / r + y + z == 3
        rows.append([1, left, r, right])
        # Neither equal turns nor payment receipts give this relative price.
        assert r != 1 and (left + r + right) / 3 != r
        for delta in (0, 1):
            cost_a = 3 + 7 * r + left + right + (3 - left - right - r)
            cost_b = 3 - delta * y + 7 / r + (1 + delta) * y + z
            assert cost_a == r * cost_b == 6 * (1 + r)
    det = R["det"](rows[:4])
    assert det == -F(1130007112270001, 1456547682350828834058240)
    print("independent clock constraints", det)


def audit(name, record, start, peers):
    _, _, u, v = DESIGNS[name]
    periods, rates, rs = D["design"](*DESIGNS[name])
    words = C["read"](name, periods, start, peers, record, plan, rates)
    extra, back = R["second"](peers, record, start, words[1])
    if name == "I":
        short_intervals(extra)
    assert tuple(F(sum(w), len(w)) for w in words) == rs
    for child, length, ret in [(35, 329, 144), (37, v, u)]:
        w = back[child]
        assert len(w) == sum(words[1]) == 329 * v
        assert w == w[:length] * (len(w) // length)
        assert sum(w[:length]) == ret and not w[-1]
    outer = (rs[0], rs[2], F(144, 329), F(u, v))
    rows = D["count"](words, extra)
    n = sum(rows.values())
    assert n == prod(periods) * (3 - sum(rs))
    law = {k: F(t, n) for k, t in rows.items()}
    assert len(law) == 48 and law == R["lists"](outer)
    G = R["model"](outer)
    paths = {k: R["path"](k) for k in law}
    for i, j in product(range(5), repeat=2):
        assert sum(p * paths[k][i][j] for k, p in law.items()) == G[i][j]
    marks = {k: sum(1 << i for i in range(5) if m[i][i]) for k, m in paths.items()}
    counted = {}
    for z in range(1, 32):
        ids = [j for j in range(5) if z & (1 << j)]
        counted[z] = sum(p for k, p in law.items() if marks[k] & z == z)
        assert counted[z] == R["det"](R["sub"](G, ids, ids))
    assert (n, n * counted[31]) == TARGETS[name]
    print(name, n, "trials by recurrence, five marks", int(n * counted[31]))
    return law, G, counted


def further(native=False):
    raw = decompress((HERE / "seven.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if native:
        periods = [D["design"](*v)[0] for v in DESIGNS.values()]
        assert C["acquire"](list(DESIGNS), periods, plan) == raw
    both = []
    for (books, peers, first, _), records in zip(
        C["SRC"]["captures"](), json.loads(raw), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(i) for i in range(3))) % 3
            for u, w in books.items()
        }
        both.append(
            tuple(
                audit(name, record, start, peers)
                for name, record in zip(DESIGNS, records, strict=True)
            )
        )
    assert len(both) == 2 and both[0] == both[1]
    return both[0]


def records(native=False):
    _, control, d47 = R["check"]()
    data = (D["check_a"](), d47, D["check"]()) + further(native)
    assert len(data) == 7 and all(named[2][7] == F(1, 5) for named in data)
    clocks(data)
    return data, control


def check(native=False):
    return records(native)[0]


def verify(native=False):
    # Reuse one archive replay for all three independent comparisons.
    data, control = records(native)
    run_path(str(HERE / "reciprocal.py"))["check"](data)
    run_path(str(HERE / "projection.py"))["compare_records"](data, control)
    run_path(str(HERE / "bend.py"))["compare"](data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--acquire" in sys.argv)
