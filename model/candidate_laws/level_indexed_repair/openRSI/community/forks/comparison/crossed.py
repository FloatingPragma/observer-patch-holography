"""Vary one mixed coincidence with both local report tables fixed."""

from collections import Counter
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
T = run_path(str(HERE / "together.py"))
R = T["R"]
C = R["C"]
ROWS = ("Dp", "Dm", "Dp3", "Dm3")
NEW = tuple(f"{name}-{col}" for name in ROWS for col in "BC")
PERIOD = (123, 703, 81)
N = 3876195
TARGETS = (
    (202119, 203767, 202750),
    (199743, 201389, 200360),
    (201897, 203544, 202527),
    (199965, 201612, 200583),
)
RATES = (F(16, 41), F(13, 27), F(144, 329), F(20, 47))
REF = R["lists"](RATES)
CELLS = tuple(product(range(4), range(3)))
# Same turn, then the case where the second reply comes from the preceding turn.
LEFT = ((-8, 7), (8, -7), (-6, 6), (6, -6))
RIGHT = ((-13, 34), (34, -13), (-13, -13))


def schedule(name):
    row, col = name.split("-")
    p = C["policy"](row)
    if col != "A":
        a, b = {"B": (1, 6), "C": (7, 2)}[col]
        word = p[37]
        assert word[a - 1] == 1 and word[b - 1] == 0
        word[a - 1] = 0
        word[b - 1] = 1
    return p


def records(native):
    fresh = decompress((HERE / "crossed.gz").read_bytes())
    assert (
        sha256(fresh).hexdigest()
        == "4926e7044bad3afe32c969fb444d03b071a72d782852c16ddd020b7ab88aba6f"
    )
    if native:
        assert fresh == C["acquire"](NEW, [PERIOD] * len(NEW), schedule)
    old = decompress((HERE / "calls.gz").read_bytes())
    assert sha256(old).hexdigest() == C["DIGEST"]
    for (books, peers, first, _), prev, new in zip(
        C["SRC"]["captures"](), json.loads(old), json.loads(fresh), strict=True
    ):
        start = {
            u: (first[u] + sum(w.count(j) for j in range(3))) % 3
            for u, w in books.items()
        }
        data = dict(zip(NEW, new, strict=True))
        data.update({s + "-A": prev[C["NAMES"].index(s)] for s in ROWS})
        trials = {}
        for i, j in CELLS:
            name = ROWS[i] + "-" + "ABC"[j]
            raw = data[name]
            words = C["read"](name, PERIOD, start, peers, raw, schedule)
            extra, back = R["second"](peers, raw, start, words[1])
            assert (len(back[35]), len(back[37])) == (329, 329)
            assert back[37] == back[37][:47] * 7
            tips = words[0], words[2], back[35], back[37]
            assert all(w[-1] == 0 for w in tips)
            assert tuple(F(sum(w), len(w)) for w in tips) == RATES
            counts = R["census"](words, extra)
            assert sum(counts.values()) == N and set(counts) == set(REF)
            assert sum(v for r, v in counts.items() if sum(r[2:]) == 3) == TARGETS[i][j]
            assert counts == predicted(i, j)
            trials[i, j] = counts
        balance_control(start, peers, prev)
        yield trials


def absent(book):
    totals = Counter()
    for (h, k, i, j, u, v), count in book.items():
        if h == 38:
            totals[33] += count * (2 - i - j)
        elif k == 33:
            totals[38] += count * (2 - u - v)
        else:
            totals[0] += count
    return totals


def balance_control(start, peers, previous):
    # Original A and A2, distinct from the column labels in this experiment.
    rates = []
    for name in ("A", "A2"):
        idx = C["NAMES"].index(name)
        raw = previous[idx]
        words = C["read"](name, C["PERIODS"][idx], start, peers, raw)
        extra, back = R["second"](peers, raw, start, words[1])
        rates.append(
            tuple(F(sum(w), len(w)) for w in (words[0], words[2], back[35], back[37]))
        )
        table = T["D"]["count"](words, extra)
        counts = absent(table)
        freq = Counter()
        for row, p in table.items():
            freq[row[2:]] += p
        # In counts the conditional KL is at most the conditional chi-square.
        upper = sum(
            p * (F(p * T["ways"](r[2:]), freq[r[2:]]) - 1)
            for r, p in table.items()
            if p
        )
        if name == "A":
            assert sum(table.values()) == 792153
            assert counts == {33: 287974, 38: 287707, 0: 287297}
            excess = counts[33] + counts[38] - 2 * counts[0]
            assert 0 < upper < 170 < F(excess, 3) and excess == 1087
        else:
            assert sum(table.values()) == 7921530
            assert counts[0] == counts[33] == counts[38] == 2876931 and upper > 0
        print(name, "balance", counts, "loss bound in counts", float(upper))
    assert rates[0] == rates[1]


def predicted(i, j):
    def weight(bits, rates, offset):
        base = prod(p if b else 1 - p for b, p in zip(bits, rates, strict=True))
        return base + (-1) ** sum(bits) * offset

    table = {}
    for row in REF:
        h, k, *bits = row
        x = F(LEFT[i][h != 0], 3321)
        y = F(RIGHT[j][k == 35], 47 * 329)
        table[row] = weight(bits[:2], RATES[:2], x) * weight(bits[2:], RATES[2:], y)
    scale = F(N) / sum(table.values())
    return {r: v * scale for r, v in table.items()}


def combine(trials, w):
    return {r: sum(w[i, j] * trials[i, j][r] for i, j in CELLS) for r in REF}


def observe(delta):
    # Both local tables include the direction of the shared contact.
    assert sum(delta.values()) == 0
    assert all(not any(c.values()) for c in T["LOCAL"]["strata"](delta))
    path = {r: R["path"](r) for r in REF}
    assert all(
        sum(delta[r] * path[r][i][j] for r in REF) == 0
        for i, j in product(range(5), repeat=2)
    )
    bits = {
        r: sum(t << i for i, t in enumerate(T["marks"](p))) for r, p in path.items()
    }
    m = {k: sum(v for r, v in delta.items() if bits[r] & k == k) for k in range(1, 32)}
    return {k: v for k, v in m.items() if v}


def panel(a, b):
    return {(i, j): a[i] * b[j] for i, j in CELLS}


def check_change(books, base, change, masks, rho):
    # All margins of the schedule table stay fixed.
    assert all(sum(change[i, j] for i in range(4)) == 0 for j in range(3))
    assert all(sum(change[i, j] for j in range(3)) == 0 for i in range(4))
    assert all(abs(v) < base[k] for k, v in change.items())
    delta = combine(books, change)
    assert observe(delta) == masks
    assert prod(F(T["ways"](r[2:])) ** v for r, v in delta.items()) == rho**12
    target = combine(books, base)
    # The linear log-count difference is 12 log(rho), before normalization.
    bound = sum(F(v * v, target[r]) for r, v in delta.items())
    # A nonconstant conditional always exists at both endpoints.
    for sign in (-1, 1):
        after = combine(books, {k: v + sign * change[k] for k, v in base.items()})
        assert all(after[r] == target[r] + sign * v > 0 for r, v in delta.items())
        assert len({v for r, v in after.items() if not any(r[2:])}) > 1
    assert bound < F(3, 10000)
    if rho > 1:
        assert 0 < bound < 12 * (1 - 1 / rho)
    else:
        assert rho == 1
        histogram = Counter()
        for row, d in delta.items():
            histogram[sum(row[2:]) + 2] += d
        assert not any(histogram.values())
    print(
        "changed inclusions", masks, "factor", rho, "loss bound in counts", float(bound)
    )
    return delta


def slopes(books):
    # Single-pair readings are independent even with all local tables fixed.
    directions = []
    for left in ((6, -6, -7, 7), (0, 0, 1, -1)):
        for right in ((1, 0, -1), (0, 1, -1)):
            m = observe(combine(books, panel(left, right)))
            pairs = [m.get(k, 0) for k in (9, 12, 17, 20)]
            directions.append(pairs)
            x, y, z, w = pairs
            assert m.get(31, 0) == -x - 2 * y - w
    assert abs(R["det"](directions)) == 12**4

    # Condition on the exterior report alone. These are exact cycle counts.
    def readings(r):
        _, _, i, j, u, v = r
        n = i + j + u + v
        marks = T["marks"](R["path"](r))
        a, b, c, d, e = marks
        return (
            1,
            a * b * c,
            b * d * e,
            n,
            n * (n - 1) // 2,
            int(n == 3),
            int(i + j == 2 or u + v == 2),
            b,
            (1 - b) * n,
        )

    # Count absent exterior marks at the payer on shared cuts.
    for book in books.values():
        totals = absent(book)
        assert totals[33] == totals[38] == totals[0] > 0
    vectors = {r: readings(r) for r in REF}
    table = [
        [sum(books[key][r] * vectors[r][j] for r in REF) for j in range(9)]
        for key in CELLS
    ]
    assert len({row[7] for row in table}) == 1
    for size, va, vb, n, _, _, both, shared, without in table:
        assert both == va + vb + without - n + 4 * shared - 2 * size
    value = R["det"]([row[:7] for row in table[:7]])
    assert value == -2422504596471965280
    print("seven count columns", value)


def verify(native=False):
    books, other = records(native)
    assert books == other
    base = {(i, j): (13, 13, 21)[j] for i, j in CELLS}
    total = 188 * N
    assert sum(base.values()) == 188
    assert combine(books, base) == {r: total * v for r, v in REF.items()}
    slopes(books)
    mix = panel((6, -6, -7, 7), (1, 0, -1))
    d = check_change(books, base, mix, dict.fromkeys((17, 21, 25, 29), -12), F(25, 24))
    assert {k: v for k, v in d.items() if v} == {
        (0, 35, i, 0, 0, v): -12 * (-1) ** (i + v)
        for i, v in product(range(2), repeat=2)
    }
    five = panel((0, 0, 1, -1), (1, 0, -1))
    check_change(
        books,
        base,
        five,
        {17: -12, 20: 12, 21: -12, 23: -12, 25: -12, 28: 12, 29: -12, 31: -12},
        F(144, 125),
    )
    one = panel((6, -6, -8, 8), (1, 0, -1))
    two = panel((6, -6, -7, 7), (0, 1, -1))
    control = {k: one[k] - two[k] for k in CELLS}
    check_change(
        books, base, control, {9: 12, 13: 12, 27: -12, 20: -12, 28: -12, 23: 12}, F(1)
    )
    print("All twelve schedules and the three comparisons passed", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--acquire" in sys.argv)
