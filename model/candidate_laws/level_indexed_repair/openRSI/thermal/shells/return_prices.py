"""Exact clock comparisons on all 20 native books. See RETURN_PRICES.md."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("extra_ten.py")))


def stops(book):
    """At 23 choose either intake ends or payout ends, never a date inside."""
    intake, payout = {}, {}
    posting = count = 0
    for incoming, group in groupby(book, key=lambda peer: peer > 0):
        size = len(list(group))
        posting += size
        if incoming:
            count += size
            intake[23, posting] = count
        else:
            assert posting == 2 * count
            payout[23, posting] = count
    assert list(intake.values()) == list(payout.values())
    return intake, payout


def graph(books):
    """Local order and direct payments, with no completion-before-delivery arc."""
    parents = A["T"]["predecessors"](books)
    return {x: parents[x] for x in TopologicalSorter(parents).static_order()}


def windows(arcs, counts, receipts):
    """Extremal comparable stops at 23. None denotes an open end."""
    past = {}
    future = {}
    for v, ps in arcs.items():
        past[v] = counts.get(v, max((past[u] for u in ps), default=0))
    for v in reversed(arcs):
        if v in counts:
            future[v] = counts[v]
        if v in future:
            for u in arcs[v]:
                future[u] = min(future.get(u, future[v]), future[v])
    return [(past[e], future.get(e)) for e in receipts]


def ceiling(r, extra, intake, clip):
    """Return price ratio t, unit x and origin h at the excluded endpoint."""
    j = 6 * r - (5 if extra else 2)
    if intake and not extra:
        t = Q(j - 1, 8 * j - 31) if clip else Q(1, 5)
    else:
        t = Q(2 * (j - 1), 7 * j - 20) if clip else Q(1, 2)
    drift = t / (j - 1) if clip else 0
    x = (1 + t - drift) / 3
    return t, x, 1 - 3 * x


def advance(marks, reference, clip):
    # The first incoming mark predates the initial reference by one.
    assert marks[0] == reference - 1
    return [max(0, v - reference) if clip else v - reference + 1 for v in marks]


def margin(arcs, counts, ends, terms, clip):
    t, x, h = terms
    dates = {v: h + x * c for v, c in counts.items()}
    for events, marks, initial in ends:
        f = advance(marks, initial, clip)
        for j, (v, a) in enumerate(zip(events, f, strict=True), 1):
            dates[v] = j + t * a
    # Propagate the latest dated ancestor, including indirect paths.
    latest = {}
    gaps = []
    for v, ps in arcs.items():
        prev = max(
            (latest[u] for u in ps), default=None, key=lambda u: (u is not None, u)
        )
        if v in dates:
            if prev is not None:
                gaps.append(dates[v] - prev)
            latest[v] = dates[v]
        else:
            latest[v] = prev
    return min(gaps)


def slopes(bands, dates):
    """Bounds on a constant rate, or on the extremes of variable rates."""
    lower, upper = Q(0), None
    for i, (lo, hi) in enumerate(bands):
        for j, (a, b) in enumerate(bands[:i]):
            length = dates[i] - dates[j]
            assert length > 0
            if b is not None:
                lower = max(lower, (lo - b) / length)
            if hi is not None:
                bound = (hi - a) / length
                upper = bound if upper is None else min(upper, bound)
    assert upper is not None
    return lower, upper


def slopes_control(bands, dates, lower, upper):
    # Construct strict timings just beyond the sharp spread by an envelope.
    eps = Q(1, 10**6)
    slow, fast = upper - eps, lower + eps
    assert 0 < slow < fast
    values = [
        max(
            lo + (slow if b >= a else fast) * (b - a)
            for (lo, _), a in zip(bands, dates, strict=True)
        )
        for b in dates
    ]
    room = min(
        hi - x for x, (_, hi) in zip(values, bands, strict=True) if hi is not None
    )
    assert room > 0
    for x, (lo, hi) in zip(values, bands, strict=True):
        assert lo < x + room / 2 and (hi is None or x + room / 2 < hi)
    for i in range(1, len(dates)):
        assert slow <= (values[i] - values[i - 1]) / (dates[i] - dates[i - 1]) <= fast


def witnesses(bands, r, extra, intake, clip):
    j = 6 * r - (5 if extra else 2)
    assert bands[0][1] == 3 and bands[j - 1][1] == 3 * j
    assert bands[5][0] == 16 and bands[6][1] == (21 if extra else 22)
    if intake and not extra:
        assert bands[2][0] == 8 and bands[3][1] == 12 and bands[8][0] == 26
        return (9, j) if clip else (3, 4)
    if extra:
        assert bands[2][0] == 7 and bands[6][1] == 21
        return (6, j) if clip else (3, 7)
    assert bands[3][1] == 12 and bands[9][1] == 30
    return (6, j) if clip else (6, 10)


def together(arcs, counts, ends, price, clip):
    # Both receivers use the same conversion function to 23's count.
    # A tie is admissible only if no path orders the tied readings.
    grouped = {}
    local = {}
    for events, marks, reference in ends:
        f = advance(marks, reference, clip)
        limits = windows(arcs, counts, events)
        for j, (v, g, (a, b)) in enumerate(zip(events, f, limits, strict=True), 1):
            t = local[v] = j + price * g
            lower, h = grouped.get(t, (0, None))
            if h is None or (b is not None and b < h):
                h = b
            assert h is None or max(lower, a) < h
            grouped[t] = (max(lower, a), h)
    past = {}
    for v, ps in arcs.items():
        prev = max((past[u] for u in ps), default=0)
        if v in local:
            assert local[v] > prev
        past[v] = local.get(v, prev)
    dates = sorted(grouped)
    return [grouped[t] for t in dates], dates


def compare(arcs, ends, counts, r, extra, intake, clip):
    events, marks, initial = ends[1]
    bands = windows(arcs, counts, events)
    mid, last = witnesses(bands, r, extra, intake, clip)
    first = 4 if not clip and not extra and not intake else 1
    wall = ceiling(r, extra, intake, clip)
    t, x, _ = wall
    f = advance(marks, initial, clip)
    assert f == [max(0, 3 * (j // 3) - int(clip)) for j in range(6 * r)]
    # At the limiting assignment, both enclosing inequalities are tight.
    a, c = bands[first - 1][1], bands[mid - 1][0]
    d = bands[last - 1][1]
    assert (c - a) * x == mid - first + t * (f[mid - 1] - f[first - 1])
    assert (d - c) * x == last - mid + t * (f[last - 1] - f[mid - 1])
    assert (c - a) * (f[last - 1] - f[mid - 1]) > (d - c) * (f[mid - 1] - f[first - 1])
    assert margin(arcs, counts, ends, wall, clip) == 0
    assert margin(arcs, counts, ends, (Q(0), Q(1, 3), Q(1, 6)), clip) > 0
    assert margin(arcs, counts, ends, ceiling(6, False, intake, clip), clip) >= 0

    for price in (Q(19, 20), Q(77, 79)):
        dates = [j + price * v for j, v in enumerate(f, 1)]
        low, high = slopes(bands, dates)
        if extra:
            assert (low, high) == (2, 5 / (1 + 3 * price))
        elif intake:
            assert (low, high) == (Q(5, 2), 4 / (1 + 3 * price))
        else:
            assert (low, high) == (2, 14 / (4 + 6 * price))
        slopes_control(bands, dates, low, high)
        both, times = together(arcs, counts, ends, price, clip)
        a, b = slopes(both, times)
        assert a == low
        assert b == (high if intake and not extra else 1 / (2 * price - 1))
        slopes_control(both, times, a, b)
        if clip:
            stop = 4 if intake and not extra else 7
            lower, upper = slopes(bands[: stop - 1], dates)
            assert lower < upper
            lower, upper = slopes(bands[:stop], dates)
            assert lower > upper


def check():
    total = 0
    for key, opening, *rows in A["read"]():
        rev = key[0]
        assert key[1:] == [0, 0, 1, 113, 118] and opening[0] == [121, 122]
        assert [row[0] for row in rows] == [
            [21, n, 38, n, 10, e] for n, e in product(A["SIZES"], (0, 1))
        ]
        for menu, words, marks in rows:
            n, extra = menu[1], menu[-1]
            assert A["start"](opening, rev, n, extra).finish().report() == (
                words,
                marks,
            )
            books = A["P"]["decode"](words, rev)
            arcs = graph(books)
            ends = [
                ([(u, i) for i, v in enumerate(books[u], 1) if v > 0], m, initial)
                for u, m, initial in zip((19, 40), marks, (122, 121), strict=True)
            ]
            for intake, counts in zip((True, False), stops(books[23]), strict=True):
                for clip in (True, False):
                    compare(arcs, ends, counts, n // 20, extra, intake, clip)
            total += 1
    assert total == 20
    print(
        "20 native books. All 80 three-observer ceilings and 160 pairs of rate bounds pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
