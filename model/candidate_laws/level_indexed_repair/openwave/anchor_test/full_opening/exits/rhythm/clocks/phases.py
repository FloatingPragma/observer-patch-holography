"""Check two periodic clocks on the signed 1744 records. See PHASES.md."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "read.py"))
F = run_path(str(HERE.parent / "frequency" / "read.py"))


def direct(books, u, v, receipts=False):
    """Last tick through the issue, first tick at or after arrival."""

    def ticks(w):
        if not receipts:
            return books.ticks[w]
        return [i for i, b in enumerate(books.rows[w], 1) if b >= 251]

    a, b = ticks(u), ticks(v)
    return [
        (bisect_right(a, i), bisect_left(b, j) + 1)
        for i, j in zip(books.sent[u][v], books.got[v][u], strict=True)
    ]


def prices(books, receipts):
    ab = [
        (i, j)
        for i, j in direct(books, 11, 18, receipts)
        if 151 <= i <= 210 and 121 <= j <= 168
    ]
    ba = [
        (t, k)
        for t, k in direct(books, 18, 11, receipts)
        if 151 <= k <= 210 and 121 <= t <= 168
    ]
    low = max(Q(t - j, k - i) for i, j in ab for t, k in ba if k > i and t > j)
    high = min(Q(j - t, i - k) for i, j in ab for t, k in ba if k < i and t < j)
    assert low >= high
    return low, high


def date(i, pattern, period):
    n, k = divmod(i - 1, len(pattern))
    return period * n + pattern[k]


def check_paths(g, double):
    a, b = g.ticks[11][150:210], g.ticks[18][120:168]
    assert len(a) == 60 and len(b) == 48

    def paths(first, second, u, v):
        for i, z in enumerate(first, 1):
            j = bisect_left(second, g.front(u, z, True)[v])
            if j < len(second):
                yield i, j + 1

    ab = list(paths(a, b, 11, 18))
    ba = list(paths(b, a, 18, 11))
    for small in (True, False):
        if small:
            x = [date(i, (0, 5, 14, 15, 16), 20) for i in range(1, 61)]
            y = [date(j, (0, 10, 13), 15) + (11 if double else 8) for j in range(1, 49)]
            assert x[6] < 30 < x[7]
        else:
            p = (0, 1, 7, 8, 9, 10, 19, 20, 21, 22, 31, 32, 42, 43, 44)
            x = [date(i, p, 48) for i in range(1, 61)]
            y = [4 * (j - 1) + (10 if double else 5) for j in range(1, 49)]
            assert x[9] < 24 < x[10]
        for row in (x, y):
            assert all(a < b for a, b in zip(row, row[1:]))
        assert all(x[i - 1] < y[j - 1] for i, j in ab)
        assert all(y[j - 1] < x[i - 1] for j, i in ba)


def check():
    census = [Counter(), Counter()]
    for flip, cold, rows in F["archive"]():
        slots, h0, lane = F["X"]["initial"](1744, flip, cold)
        for case, ((prep, one, zero), (setup, trigger, pages, _), _) in zip(
            list(F["trials"]())[:21], rows[:21], strict=True
        ):
            assert case == (tuple(prep), one, zero)
            h, turn = h0, lane
            for donor, expected in zip(prep, setup, strict=True):
                h, turn, books = F["X"]["replay"](h, slots, [donor], turn)
                assert books == expected
            F["replay"](h, slots, turn, one, zero, trigger, pages)
            g = C["Books"](slots, pages)
            for t in (0, 1):
                census[t][prices(g, t)] += 1
            bb = prep == [37, 37]
            check_paths(g, bb)
            # Read all comparisons in each of two interior turns.
            for r in (1, 2):
                a, b = 150 + 15 * r, 120 + 12 * r
                ab = {(i - a, j - b) for i, j in direct(g, 11, 18)}
                ba = {(j - b, i - a) for j, i in direct(g, 18, 11)}
                if bb:
                    assert {(2, -1), (5, 2), (11, 7)} <= ab
                    assert {(3, 7), (6, 11), (9, 14), (12, 18)} <= ba
                elif not prep:
                    assert {(3, 2), (6, 3), (9, 6), (12, 8)} <= ab
                    assert {(1, 3), (4, 7), (7, 11), (10, 13)} <= ba
                elif prep == [34, 37]:
                    assert {(6, 3), (12, 8)} <= ab
                    assert {(1, 3), (10, 14)} <= ba
            if prep == [34, 37]:
                assert {(156, 123), (162, 128)} <= set(direct(g, 11, 18))
                assert {(121, 153), (130, 164)} <= set(direct(g, 18, 11))
    assert census[0] == {(1, Q(2, 3)): 30, (2, Q(1, 2)): 12}
    assert sum(census[1].values()) == 42 and census[1][Q(4, 5), Q(4, 5)] == 3
    print("Issue and receipt bounds", *census)
    print("Both phase calendars preserve every path on 42 releases.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
