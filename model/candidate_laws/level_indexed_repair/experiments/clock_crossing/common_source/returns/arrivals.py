"""Verify the individual arrivals, the transferred reports and cancellation of slot effects."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "books.py"))
M = run_path(str(HERE / "marks.py"))
P = run_path(str(HERE / "precision.py"))
S = run_path(str(HERE / "system.py"))
RING = (0, 3, 6, 21, 22, 13, 14, 11, 18, 17, 4, 1, 2, 7, 8, 5)
REGISTERED = [4212, 4202, 4202, 4122, 4202, 4202, 4212, 4212,
        4202, 4212, 4212, 4212, 4212, 4202, 4212, 4212]


def arrivals(d, base, odd, even):
    assert d["options"] == dict(level=0, seed=63451, placement=1, stock=1,
                                reverse_priority=False)
    assert (d["odd"], d["even"], d["extra"]) == (odd, even, 3)
    assert all(d[k] == base[k] for k in ("law", "names", "graph", "sink"))
    books = B["records"](d, RING)
    S["network"](books)
    for i, u in enumerate(RING):
        pair = [RING[i-1], RING[(i+1) % len(RING)]]
        if (odd if u % 2 else even):
            pair.reverse()
        assert d["intake"][u][:2] == pair
        assert books[u][0][0] == (3, tuple(d["intake"][u]))
        if u % 2:
            assert books[u][0][1][1][:2] == tuple(pair)
    reports = 0
    slots = Counter()
    intervals = {}
    readers = {tuple(r["readers"]): r for r in d["readers"]}
    assert len(readers) == len(d["readers"]) == 16
    for i in range(1, len(RING), 2):
        v = RING[i]
        for sign, u in ((1, RING[i-1]), (-1, RING[(i+1) % len(RING)])):
            a = d["intake"][v].index(u)
            b = d["intake"][u].index(v)
            assert a == int(odd if sign == 1 else not odd)
            assert b == int(not even if sign == 1 else even)
            # Both links are the first on that direction after each launch.
            # The even relay already sent once at launch.
            assert books[v][2][v, u, 1][0] == books[u][2][u, v, 2][0] == 3
            assert list(books[u][1])[b] == (v, u, 1)
            assert list(books[v][1])[3+a] == (u, v, 2)
            edge = i-1 if sign == 1 else i
            intervals[edge] = list(books[v][1]).index((u, v, 2))+1-3
            r = readers[u, v]
            assert r["seed"] == 63451
            incoming, reply = r["reports"]
            assert incoming == M["prior"](books, v, u)
            assert reply == M["prior"](books, u, v)
            assert incoming[b] == reply[3+a] == 3
            reports += len(incoming)+len(reply)
            for station in (u, v):
                slots[station, a, b] += sign
    return books, reports, slots, [intervals[i] for i in range(len(RING))]


def check():
    base = B["load"]()[0]
    residuals = Counter()
    reports = 0
    intervals = {}
    inputs = None
    for d, (odd, even) in zip(B["read"]("priority"), product((False, True), repeat=2), strict=True):
        books, n, slots, intervals[odd, even] = arrivals(d, base, odd, even)
        links = [(got, sent) for _, got, sent in books]
        if inputs is None:
            inputs = links
        assert links == inputs
        reports += n
        residuals.update(slots)
        prices = B["cycle_prices"](d, d["trials"], RING)
        # Preserve the failed second entry of PRIORITY_PLAN.md.
        misses = [(a, b, x, y) for a, b, x, y in
                  zip(RING, RING[1:]+RING[:1], REGISTERED, prices, strict=True) if x != y]
        assert misses == [(3, 6, 4202, 4212)]
        diff = Counter(prices[::2])
        diff.subtract(prices[1::2])
        assert +diff == {4202: 1} and -diff == {4122: 1}
    assert len(residuals) == 64 and not any(residuals.values())
    assert reports == 6128
    # In the illustrative conversion one unit of cost reads one credit.
    # This scale is chosen, not estimated by the comparison.
    response = [Fraction(x, 6480) for x in prices]
    assert P["verify"](intervals, response) == Fraction(1, 1296)
    # A clock whose fourth-to-fifth increment changes with the odd
    # priority switch evades this particular bound. No claim of calibration.
    changed = {s: [x+Fraction(1, 324)*int(s[0] and x == 2) for x in row]
               for s, row in intervals.items()}
    assert P["verify"](changed, response) == 0
    print("foreign credits", reports, "arms", 64, "plan misses per setting", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
