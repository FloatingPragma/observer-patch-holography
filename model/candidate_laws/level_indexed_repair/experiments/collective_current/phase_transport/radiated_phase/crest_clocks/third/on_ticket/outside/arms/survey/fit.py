"""Exact feasibility and closed timing inequalities for both clock surveys."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE / "transfer.py"))
LAB = SURVEY["LAB"]
C = LAB["ACTIVE"]["CLOCK"]
LOG = C["LOG"]
# Each pair names a home and a zero-based entry of its recurring book.
# Use the inequality going from that entry to its local successor.
LOWER = [(62797, 6), (63154, 0), (63159, 2), (63159, 3), (63152, 3),
         (63201, 2), (63206, 5), (63206, 1), (63156, 0), (63154, 3)]
UPPER = [(63156, 3), (63163, 2), (63166, 7), (63165, 5), (63159, 2)]


def channel(h, word, full):
    if not full:
        return int(LAB["orientation"](word) == 2)
    a, b = [v for _, v, _ in SURVEY["pair"](h)]
    third, = {v for s, v, _ in word if s == "out"} - {a, b}
    # All three inlets are present and use ascending priority.
    return 1+int(a < third)-int(b < third)


def dates(rows, full, period, flight, rest, other, first, gap, short, triple):
    """Express dates as (origin name, additive offset)."""
    ordinary = C["relative"](period, flight, rest[0], other, first, gap)
    for h, word in LOG.items():
        gaps = C["gaps"](word)
        if len(word) == 5 and len(gaps) == 2 and 0 in gaps.values():
            # Consecutive receipts can straddle the cut.
            i = max(gaps)
            price = rest[channel(h, word, full)]
            ordinary[h][i] = (h, price if gaps[i] == 0 else 2*period-price)
        if h in (62795, 62797):
            ordinary[h][1] = (h, short)
        if h == 63152:
            ordinary[h][1:] = [(h, triple), (h, 2*triple)]
    for (v, j), (u, i) in C["PAIRS"].items():
        home, at = ordinary[v][j]
        ordinary[u][i] = (home, at-flight)
    drives = LAB["MULTI"] | LAB["SINGLE"] if full else LAB["MULTI"]
    result = {}
    uses = Counter()
    for u, word in rows.items():
        events, j = [], 0
        for e in word:
            side, v, _ = e
            payer = LAB["side"](e, u)
            if payer in drives:
                lane = (payer, v if payer == u else u)
                seen = lane, side
                offset = uses[seen]*period + (flight if side == "in" else 0)
                uses[seen] += 1
                events.append((lane, offset))
            else:
                assert LOG[u][j] == e
                events.append(ordinary[u][j])
                j += 1
        assert j == len(LOG.get(u, []))
        result[u] = events
    assert set(uses.values()) == {2}
    issued = {lane for lane, side in uses if side == "out"}
    received = {lane for lane, side in uses if side == "in"}
    drains = {(56724, 56819), (56828, 56819)} if full else set()
    assert received <= issued and issued - received == drains
    # Reserve both pilot replies, including the preceding odd reply across
    # the cut. Erasing optional replies preserves strict order.
    p = ordinary[1945]
    result[1945] = p[:1]+[(1950, -period+2+flight)]+p[1:4]+[(1950, 2+flight)]+p[4:]
    result[1950] = [(1950, b+i) for b in (0, period) for i in range(4)]
    for i, u in ((1, 1949), (3, 1947)):
        result[u] = [(1950, b+i+flight) for b in (0, period)]
    return result


def sharp(rows):
    # The two walks use no pilot reply dates. Verify the symbolic expressions
    # by linearity in P, t, the three priority prices and the other increments.
    for j in range(10):
        p, t, low, v, high, *args = [int(i == j) for i in range(10)]
        terms = dates(rows, True, p, t, (low, v, high), *args)
        assert C["walk"](terms, LOWER, p) == 2*p+2*t-3*v
        assert C["walk"](terms, UPPER, p) == v-p


def witness(rows, full, gap):
    if full:
        p = 27
        terms = dates(rows, True, p, 1, (9, 22, 38), 24, 3, gap, 13, 1)
    else:
        p = 16
        terms = dates(rows, False, p, 1, (14, 18), 14, 3, gap, 1, 1)
    bounds = [(a, b, x-y+1) for row in terms.values()
              for (a, x), (b, y) in C["adjacent"](row, 2*p)]
    off = C["origins"](dict.fromkeys(v for r in terms.values() for v, _ in r), bounds)
    absolute = {u: [off[v]+d-off[1950] for v, d in row] for u, row in terms.items()}
    for row in absolute.values():
        assert all(b-a >= 1 for a, b in zip(row, row[1:]+[row[0]+2*p]))
    assert absolute[1950] == [0, 1, 2, 3, p, p+1, p+2, p+3]
    assert [absolute[1945][j] for j in (1, 5)] == [3-p, 3]
    if full:
        assert C["walk"](terms, LOWER, p) == -len(LOWER)
        assert C["walk"](terms, UPPER, p) == -len(UPPER)
    assert absolute[62737][2]-absolute[62737][0] == gap
    return absolute


def check():
    small = LAB["check"]()
    all_rows = LAB["check"](True)
    # The larger exposure includes the seven-clock exposure verbatim.
    keep = {u: [e for e in w if LAB["side"](e, u) not in LAB["SINGLE"]]
            for u, w in all_rows.items()}
    assert {u: w for u, w in keep.items() if w} == small
    # The orientation fit works on seven. The two opposite failures on
    # transfer exclude every shared price for each orientation, at any scale.
    witness(small, False, 18)
    hits, _ = SURVEY["score"](all_rows)
    assert all(hits[direction, 0] and hits[direction, 2] for direction in (1, 2))
    sharp(all_rows)
    for value in (28, 43):
        witness(all_rows, True, value)
    print("Sharp spacing", Q(1, 27), "one-mark receipt gap", Q(22, 27))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
