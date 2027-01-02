"""Price the two disjoint paths outside each enclosed receipt interval."""

from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAST = run_path(str(HERE.parent / "past_93.py"))
FALL = run_path(str(HERE.parents[1] / "phase_marks/fall.py"))
E = FALL["E"]
LINK = E["T"]
PRICE = cache(FALL["minimum_gaps"])
ROUTE = (40, 23, 10, 3, 8, 19)
RATIO = Q(15, 11)


def posts(w, u, v):
    return [i for i, peer in enumerate(w[u], 1) if peer == v]


def path_cost(w, path, a, b):
    """One direct path between leaf receipts a and b. Try each middle link."""
    left, right = path[2:4]
    start = posts(w, path[0], path[1])[a - 1]
    stop = posts(w, path[-1], path[-2])[b - 1]
    lo = LINK["after"](w, path[:3], start)
    hi = 1 + LINK["before"](w, path[3:], stop)
    assert w[left][lo - 1] == path[1] and w[right][hi - 1] == -path[-2]
    choices = []
    for i, j in zip(posts(w, left, -right), posts(w, right, left), strict=True):
        if lo < i and j < hi:
            assert i <= 895 and hi <= 895
            choices.append(PRICE(i - lo) + PRICE(hi - j))
    # No sum over alternative crossings. One ordered link suffices.
    assert choices
    return max(choices)


def check_source(w, x, rev):
    readings = {}
    for u, f in ((3, x), (10, 1040 - x)):
        stock = 1 + f
        labels = []
        for peer in w[u]:
            stock += 1 if peer > 0 else -1
            assert stock >= 1
            labels.append((stock, peer))
        assert stock == 1
        # All used donor entries lie in the past of leaf receipt 93 or earlier.
        assert len(set(labels[:895])) == 895
        readings[u] = labels
    # At 10 the short signed segment repeats, but the balances change.
    first, last = E["window"](w, ROUTE[:3], 1, 93)
    lo, hi = E["window"](w, ROUTE[:3], 45, 49)
    assert (lo, hi) == (447 - rev, 467)
    block = w[10][lo - 1 : hi]
    assert sum(v < 0 for v in block) == 14
    starts = [
        i
        for i in range(first, last - len(block) + 2)
        if w[10][i - 1 : i - 1 + len(block)] == block
    ]
    assert starts == [lo + 58 * j for j in range(-7, 8)]
    assert [readings[10][i - 1][0] for i in starts] == [
        1040 - x - 12 - rev - 20 * j for j in range(15)
    ]


def compare(rev, words):
    common = PAST["common_past"](words[312], words[728], rev)
    assert all(len(common[u]) == 186 for u in (19, 40))
    assert all(len(common[u]) >= 895 for u in (3, 10))
    marks = {x: PAST["fronts"](raw, rev) for x, raw in words.items()}
    books = {x: LINK["decode"]([rev], raw) for x, raw in words.items()}
    for x, w in books.items():
        check_source(w, x, rev)
        assert all(marks[x][i][:94] == marks[312][i][:94] for i in (0, 1))

    # I_k on 40 encloses J_k on 19 in A. J_k encloses I_(k+1) in B.
    # Both excitations are denominated in 40's units, in their own trial.
    a = b = Q(0)
    outer = (1, 93)
    for k in range(15):
        middle = PAST["nesting"](marks, 1, 2 * k + 1)
        inner = PAST["nesting"](marks, 1, 2 * k + 2)
        forward, back = ROUTE, ROUTE[::-1]
        alpha = path_cost(books[312], forward, outer[0], middle[0])
        alpha += path_cost(books[312], back, middle[1], outer[1])
        beta = path_cost(books[728], back, middle[0], inner[0])
        beta += path_cost(books[728], forward, inner[1], middle[1])
        a += RATIO**k * alpha
        b += RATIO ** (k + 1) * beta
        outer = inner
        if k < 11:
            continue
        ends = {E["window"](w, ROUTE[:3], *inner) for w in books.values()}
        assert len(ends) == 1
        lo, hi = ends.pop()
        assert hi <= 895
        n = hi - lo + 1
        c = RATIO ** (k + 1) * FALL["cost"](n, False)
        yield inner, n, a, b, c


def check():
    runs = PAST["R"]["read"](HERE / "records.json.gz", PAST["DIGEST"])
    results = []
    for key, *rows in runs:
        if key[3]:
            continue
        rev = key[0]
        assert key == [rev, 0, 0, 0, 113, 118] and rev == bool(results)
        words = {
            x: raw
            for (x, y, h, k, mode), _, raw in rows
            if x in (312, 728) and y == 1040 - x and h == k == 0 and mode == -1
        }
        results.append(list(compare(rev, words)))
    assert len(results) == 2
    for i, (interval, size, floors) in enumerate(
        (
            ((37, 58), 199, (1273, 1292, 7836, 10401)),
            ((39, 55), 137, (1822, 1641, 7210, 10674)),
            ((43, 52), 83, (2401, 2430, 5718, 10549)),
            ((45, 49), 21, (3422, 3079, 1626, 8129)),
        )
    ):
        for rev, rows in enumerate(results):
            ends, n, a, b, c = rows[i]
            assert ends == interval and n == size + rev
            if i == 0:
                assert a + c > 9109 and b + c > 9128
            values = (a, b, c, a + b + c)
            assert all(v > f for v, f in zip(values, floors, strict=True))
            if not rev:
                assert tuple(map(int, values)) == floors
        print(i + 12, "pairs, 40", interval, "lower bounds", floors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
