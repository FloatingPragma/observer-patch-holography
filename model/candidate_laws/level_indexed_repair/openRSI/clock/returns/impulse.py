"""Signed intervals and the minimum accumulated proper acceleration at 8."""

from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from runpy import run_path


def contacts(book, owner):
    return [i for i, x in enumerate(book) if x == owner]


def controls(a, r, s, t, dmax):
    # Chronological contacts as (19 entry, 8 entry, sent by 19).
    chain = sorted(
        [(x, y, True) for x, y in zip(a, r, strict=True)]
        + [(x, y, False) for x, y in zip(t, s, strict=True)]
    )
    # Reachable difference of proper dates X-Y. None means unbounded.
    low = high = None
    prev = None
    limits = []
    for x, y, fwd in chain:
        if prev is not None:
            i, j, old = prev
            dx, dy = x - i, y - j
            assert dx > 0 and dy > 0
            if low is not None:
                low += dx - 3 * dy
            if high is not None:
                high += dmax * dx - dy
            # Alternative with uniform clocks, quarter-unit separation and
            # straight signals. A timelike excursion joins these endpoints.
            four_dt = 4 * dx + (1 if fwd else -1) - (1 if old else -1)
            assert 0 < 4 * dy < 10000 * four_dt
        if fwd:
            high = 0 if high is None else min(high, 0)
        else:
            low = 0 if low is None else max(low, 0)
        assert low is None or high is None or low <= high
        limits.append((low, high))
        prev = (x, y, fwd)
    # Select a witness backwards. For each interval choose the two
    # durations separately and check the tick bounds and the signs.
    z = limits[-1][0]
    assert z is not None
    for j in range(len(chain) - 1, 0, -1):
        x, y, fwd = chain[j]
        assert z <= 0 if fwd else z >= 0
        dx, dy = x - chain[j - 1][0], y - chain[j - 1][1]
        lo, hi = limits[j - 1]
        first = z - (dmax * dx - dy)
        prev_z = first if lo is None else max(lo, first)
        assert hi is None or prev_z <= hi
        dt8 = max(dy, dx - (z - prev_z))
        dt19 = dt8 + z - prev_z
        assert dx <= dt19 <= dmax * dx and dy <= dt8 <= 3 * dy
        z = prev_z
    assert z <= 0 and chain[0][2]


def inspect(base, row):
    books = base["decode"](row)
    arriving, paying = base["groups"](books[8], row[6], 8)
    assert len(arriving) == 200 and all(19 in part for part in arriving)
    sent = base["occurrences"](paying, 19)
    a, r = contacts(books[19], -8), contacts(books[8], 19)
    s, t = contacts(books[8], -19), contacts(books[19], 8)
    assert len(a) == len(r) == 200 and len(s) == len(t) == len(sent)
    assert sent[0] == 3 and sent[-21:] == list(range(160, 201, 2))
    assert len(sent) in (101, 102)
    assert all(a[i - 1] < t[j] and r[i - 1] < s[j] for j, i in enumerate(sent))
    assert all(t[j] < a[i] and s[j] < r[i] for j, i in enumerate(sent[:-1]))
    assert all(t[j] - a[i - 1] == 1 for j, i in enumerate(sent))
    assert all(a[i] - t[j] == 3 for j, i in enumerate(sent[:-1]))
    assert all(a[i] - a[i - 1] == 3 + (i in sent) for i in range(1, 200))

    inside = [s[j] - r[i - 1] for j, i in enumerate(sent)]
    after = [r[i] - s[j] for j, i in enumerate(sent[:-1])]
    # Each disjoint window runs between two consecutive replies.
    gaps = [Q(3 * d, g) for g, d in zip(after, inside[1:], strict=True)]
    factors = prod(max(1, q) for q in gaps)
    # The two-sided test includes the turnaround before the first reply.
    both = [
        Q(9 * d * e, g * g)
        for d, e, g in zip(inside[:-1], inside[1:], after, strict=True)
    ]
    assert min(both) >= Q(9, 8)
    assert prod(both) == factors**2 * Q(inside[0], inside[-1])
    assert prod(both) > Q(68, 25) ** 197
    end = tuple(gaps[-20:])
    assert end == end[:2] * 10
    dmax = max(inside)
    assert min(after) == 1
    for j, i in enumerate(sent):
        assert all(s[j] - r[k] <= dmax * (t[j] - a[k]) for k in range(i))
        assert all(a[k] - t[j] <= 3 * (r[k] - s[j]) for k in range(i, 200))
    controls(a, r, s, t, dmax)
    first = after.index(1)
    top = max(inside[first + 1 :])
    assert top == dmax
    assert end[:2] in ((9, Q(3, 2)), (Q(3, 2), 9), (6, 3), (3, 6))
    return (
        (row[0], dmax),
        (inside[-2], after[-1]),
        end[:2],
        (min(gaps), max(gaps), len(gaps), sum(q > 1 for q in gaps), factors),
    )


def check():
    menu = run_path(str(Path(__file__).with_name("menu.py")))
    base, x = menu["BASE"], menu["PANEL"]
    t, c, u = [base[k] for k in "TCU"]
    tables, last, tail, totals = Counter(), Counter(), Counter(), []
    for factory in (t["records"], c["records"], lambda: u["records"](t), x["records"]):
        for row in factory():
            typ, pair, end, summary = inspect(base, row)
            tables[typ] += 1
            last[pair] += 1
            tail[end] += 1
            totals.append(summary)
    assert tables == {(False, 3): 496, (True, 2): 368, (True, 3): 96, (True, 4): 32}
    assert last == {(3, 2): 352, (2, 1): 352, (1, 1): 288}
    assert tail == {(9, Q(3, 2)): 352, (6, 3): 352, (Q(3, 2), 9): 144, (3, 6): 144}
    assert len(totals) == 992
    assert all(
        lo == 1 and 6 <= hi <= 12 and n in (100, 101) and 97 <= wins <= 99
        for lo, hi, n, wins, _ in totals
    )
    least = min(v[-1] for v in totals)
    assert least == Q(
        1797010299914431210413179829509605039731475627537851106401, 140737488355328
    )
    # exp(1) is below 2.72 by its convergent power series.
    assert Q(65, 24) + Q(1, 120) * Q(6, 5) < Q(68, 25)
    assert least > Q(68, 25) ** 99
    print("Settings by reversed priority and maximum turnaround", tables)
    print("First two ratios after 160", tail)
    print("Every two-sided product exceeds exp(197)")
    print("Minimum product exceeds exp(99)", least)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
