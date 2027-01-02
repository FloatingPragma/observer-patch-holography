"""Three receipt clocks with and without the simultaneous unit at 10."""

from graphlib import TopologicalSorter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXTRA = run_path(str(HERE / "extra_ten.py"))
T = run_path(str(HERE / "triads.py"))
ROLES = T["ROLES"]
STEP = {19: 6, 23: 18, 40: 6}

# Period, initial dates at 23, then repeated dates at 19, 23 and 40.
FIRST = (0, 3, 5, 6, 7, 8, 9)
END19 = (4, 10, 15, 16, 23, 26)
END40 = (2, 8, 11, 15, 20, 25)
ORIGINAL = (
    26,
    FIRST,
    END19,
    (10, 11, 12, 16, 18, 19, 20, 21, 22, 24, 25, 26, 27, 29, 31, 32, 33, 34),
    END40,
)
EXTRA_UNIT = (
    26,
    FIRST,
    END19,
    (11, 12, 13, 16, 17, 18, 21, 22, 23, 24, 25, 26, 29, 31, 32, 33, 34, 35),
    END40,
)

# Vertices of the minimum total width with gaps at 23 in [4, upper].
UNIFORM = (
    72,
    (),
    (4, 20, 32, 40, 56, 60),
    tuple(range(0, 72, 4)),
    (2, 14, 26, 38, 50, 62),
)
FIVE = (
    80,
    (),
    (14, 29, 45, 49, 69, 74),
    (0, 5, 10, 14, 18, 22, 26, 30, 34, 38, 42, 46, 50, 55, 60, 65, 70, 75),
    (1, 15, 27, 41, 51, 68),
)
SIX = (
    80,
    (),
    (14, 30, 46, 50, 70, 76),
    (0, 6, 12, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 58, 62, 68, 72, 76),
    (2, 18, 30, 42, 54, 70),
)
EIGHT = (80, (), SIX[2], (0, 4, *SIX[3][2:]), SIX[4])


# The two new sharp points also control the gap spread at 40.
HALF = (*FIVE[:4], (1, 15, 27, 41, 53, 67))
# Scale by three so that the uniform period at 40 stays integral.
EVEN = (
    240,
    (),
    tuple(3 * x for x in FIVE[2]),
    tuple(3 * x for x in FIVE[3]),
    tuple(3 + 40 * i for i in range(6)),
)


def date(chart, u, i):
    """i counts receipts at u starting at one, after the purchase cut."""
    period, initial, a, b, c = chart
    assert i >= 1
    if u == 23:
        if i <= len(initial):
            return initial[i - 1]
        i -= len(initial)
    block = {19: a, 23: b, 40: c}[u]
    assert len(block) == STEP[u]
    turns, j = divmod(i - 1, len(block))
    return turns * period + block[j]


def check_chart(chart, edges, count, floor, ceiling=None):
    for u in ROLES:
        # Include at least one full repeat and its join.
        assert count[u] >= STEP[u] + 1 + (len(chart[1]) if u == 23 else 0)
        for i in range(1, count[u]):
            gap = date(chart, u, i + 1) - date(chart, u, i)
            assert gap > 0
            if u == 23:
                assert gap >= floor and (ceiling is None or gap <= ceiling)
    delays = {}
    for (u, v), pairs in edges.items():
        ds = {date(chart, v, j) - date(chart, u, i) for i, j in pairs.items()}
        assert min(ds) > 0
        delays[u, v] = ds
    return delays


def test_routes(edges, extra, rev):
    """All lower bounds use the same fresh advances in both paths."""
    first = (2, 8, 10, 4) if extra else (2, 10, 10, 4)
    second = (5, 17, 19 if extra else 20, 7)
    for i, k, m, j in (first, second):
        assert edges[19, 40][i] == j
        assert edges[19, 23][i] == k
        assert edges[23, 40][m] == j
    if extra:
        for a, b, c, d, e, f in ((1, 1, 3, 2, 8, 2), (10, 4, 13, 5, 17, 11)):
            assert edges[23, 40][a] == b
            assert edges[40, 23][b] == (f if rev else c)
            assert edges[23, 19][c] == d
            assert edges[19, 23][d] == e
            assert edges[40, 19][b] == d

        # Only two gaps of 40 are needed, even for reversed priority.
        assert edges[23, 40][4] == 2 and edges[23, 40][13] == 5
        assert edges[23, 19][3] == 2 and edges[23, 19][13] == 5
        assert edges[19, 40][2] == 4 and edges[19, 40][5] == 7
        assert edges[40, 19][1] == 2 and edges[40, 19][4] == 5
        if not rev:
            assert edges[40, 23][1] == 3 and edges[40, 23][4] == 13


def signed_dates(r, chart):
    """Check all paths between the three signed books in quarter units."""
    books = EXTRA["P"]["decode"](r.report()[0], r.rev)
    arcs = EXTRA["T"]["predecessors"](books)
    dated = {}
    for u in ROLES:
        receipt = issue = 0
        for j, entry in enumerate(books[u], 1):
            if entry > 0:
                receipt += 1
                issue = 0
            else:
                issue += 1
            assert receipt and issue < 4
            dated[u, j] = 4 * date(chart, u, receipt) + issue
    latest = {}
    for event in TopologicalSorter(arcs).static_order():
        bound = max((latest[p] for p in arcs[event]), default=-1)
        if event in dated:
            assert bound < dated[event]
        latest[event] = dated.get(event, bound)


def gap_spread(r, edges, count):
    # Normalize each chart by its receipt floor at 23.
    choices = (
        ((UNIFORM, 4, 4, 0, 4), (EIGHT, 4, 8, 4, 0))
        if r.rev
        else (
            (UNIFORM, 4, 4, 0, 8),
            (EVEN, 12, 15, 0, 12),
            (HALF, 4, 5, 2, 2),
            (SIX, 4, 6, 4, 0),
        )
    )
    for chart, floor, upper, spread, total in choices:
        signed_dates(r, chart)
        ds = check_chart(chart, edges, count, floor, upper)
        widths = {key: max(v) - min(v) for key, v in ds.items()}
        assert sum(widths.values()) == total
        gaps = [
            date(chart, 40, j + 1) - date(chart, 40, j) for j in range(1, count[40])
        ]
        assert max(gaps) - min(gaps) == gaps[0] - gaps[3] == spread
        assert date(chart, 23, 4) - date(chart, 23, 3) == floor
        assert abs(spread - floor) <= widths[23, 40] + widths[23, 19] + widths[40, 19]
        if r.rev:
            assert total == max(0, floor - spread, 2 * floor - upper)
        else:
            assert abs(spread - floor) <= widths[23, 40] + widths[40, 23]
            assert total == max(0, floor - spread, 3 * floor - 2 * upper) + max(
                0, 5 * floor - 4 * upper
            )
        if chart in (HALF, EVEN):
            assert {k: w for k, w in widths.items() if w} == {(23, 40): total}


def verify(r, extra):
    edges, latest = T["advances"](r)
    test_routes(edges, extra, r.rev)
    count = {u: latest[u][u] for u in ROLES}
    assert all(r.words[u][0] >= 3 for u in ROLES)
    assert (r.words[23][11] >= 3) == bool(extra)
    assert 12 <= T["posts"](r)[7]
    chart = EXTRA_UNIT if extra else ORIGINAL
    signed_dates(r, chart)
    assert check_chart(chart, edges, count, 1) == {
        (19, 23): {1} if extra else {1, 2},
        (19, 40): {5},
        (23, 19): {5},
        (23, 40): {2} if extra else {1, 2, 3},
        (40, 19): {8},
        (40, 23): {1 if r.rev else 3},
    }
    if not extra:
        return
    gap_spread(r, edges, count)
    vertices = (
        ((4, UNIFORM), (8, EIGHT)) if r.rev else ((4, UNIFORM), (5, FIVE), (6, SIX))
    )
    for ceiling, chart in vertices:
        ds = check_chart(chart, edges, count, 4, ceiling)
        width = {key: max(v) - min(v) for key, v in ds.items()}
        lower = (
            max(0, 8 - ceiling)
            if r.rev
            else max(0, 12 - 2 * ceiling) + max(0, 20 - 4 * ceiling)
        )
        assert sum(width.values()) == lower
        expected = {}
        if ceiling == 4:
            expected[23, 19] = 4
            if not r.rev:
                expected[40, 23] = 4
        elif ceiling == 5:
            expected[23, 40] = 2
        assert {p: w for p, w in width.items() if w} == expected


def trial(opening, rev, n, extra):
    r = T["Replay"](opening, rev, 21, n, 38, n)
    r.stock[10] += extra
    return r


def induction(opening, rev, extra):
    """Compare the start of two identical remaining services."""
    a = trial(opening, rev, 40, extra).run(39)
    b = trial(opening, rev, 60, extra).run(65)
    assert all(a.full.values()) and all(b.full.values())
    assert (a.stock, a.lane, a.hand) == (b.stock, b.lane, b.hand)
    for u in (19, 40):
        assert (len(a.words[u]), len(b.words[u])) == (18, 30)
    edges, before = T["advances"](a)
    _, after = T["advances"](b)
    test_routes(edges, extra, rev)
    for worker in before:
        assert [i + 6 for i in a.known[worker]] == b.known[worker]
        for u in ROLES:
            i, j = before[worker][u], after[worker][u]
            assert i >= (8 if u == 23 else 1) and j == i + STEP[u]
            for chart in (ORIGINAL, EXTRA_UNIT, UNIFORM, FIVE, SIX, EIGHT, HALF, EVEN):
                assert date(chart, u, j) - date(chart, u, i) == chart[0]


def check():
    controls = {}
    records = EXTRA["read"]()
    assert [key for key, *_ in records] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    for key, opening, *rows in records:
        rev = key[0]
        for extra in (0, 1):
            induction(opening, rev, extra)
        menu = list(product((40, 60, 80, 100, 120), (0, 1)))
        assert [m for m, *_ in rows] == [[21, n, 38, n, 10, e] for n, e in menu]
        for (_, words, raw), (n, extra) in zip(rows, menu, strict=True):
            r = trial(opening, rev, n, extra).finish()
            assert r.report() == (words, raw)
            ends = (r.words[19], r.words[40], raw)
            assert ends == controls.setdefault(n, ends)
            verify(r, extra)
    print("20 native trials. Same endpoint dates. Minimum S falls from 3 to 0.")
    print("All six widths can vanish at gap ratios 3/2 ordinary and 2 reversed.")
    print("Joint gap limits pass at every vertex for both priorities.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
