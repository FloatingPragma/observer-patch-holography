"""Ordered dates for two independently variable fractions of one return."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

WINDOWS = run_path(str(Path(__file__).with_name("windows.py")))
T, U, D = 33360903, 33360900, 33360925
CORNERS = tuple(product(range(2), repeat=2))


def weak(k, u, slot):
    """Four limits in return units. No equality is asserted at a physical tick."""
    n = k // 2
    if not k % 2:
        # Even register issues, odd register hears. Only T's last input moves.
        return tuple(n + a*(u == T and slot == 5) for a, _ in CORNERS)
    if slot < 3:
        # T can finish late. Its recipients can all wait for it.
        return tuple(n + a*(u == T) for a, _ in CORNERS)
    # T arrives last at U. The first two inputs can both move earlier.
    return tuple(n + 1 - b*(u == U and slot < 5) for _, b in CORNERS)


def difference(receipts, first, last):
    return tuple(y-x for x, y in zip(receipts[first], receipts[last], strict=True))


def certify(chart, books, panel, common, flip=False):
    """Check all four limits and an interior realization on the same books."""
    k = WINDOWS["ranks"](chart, books, panel)
    strict = WINDOWS["certify"](chart, books, panel, k)
    issues, receipts = {}, {}
    for address, word in books.items():
        u = int(address)
        out, inc = chart[u]
        counts = Counter()
        previous = None
        for slot in bytes.fromhex(word):
            edge = (u, out[slot]) if slot < 3 else (inc[slot-3], u)
            counts[edge] += 1
            event = (*edge, counts[edge])
            now = weak(k[event], u, slot)
            if previous is not None:
                assert all(a <= b for a, b in zip(previous, now, strict=True))
            previous = now
            (issues if slot < 3 else receipts)[event] = now
    assert {e for e in issues if e[1] != -1} == receipts.keys()
    for e, heard in receipts.items():
        assert all(a <= b for a, b in zip(issues[e], heard, strict=True))
    for a, b, term, _ in panel:
        # Only the apparatus at T changed. Keep all other terms common.
        key = (flip and T in (term[1], term[3])), term
        row = strict[term], difference(receipts, a, b)
        assert min(row[1]) >= 0
        assert common.setdefault(key, row) == row
    if (T, U, 1) in receipts and flip:
        assert chart[T][1] == sorted(chart[T][1])
    return receipts
