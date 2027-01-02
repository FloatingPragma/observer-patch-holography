"""Date a mark at 11 using only issues at 14 and matched payments."""

from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

FREQUENCY = Path(__file__).resolve().parents[1]
F = run_path(str(FREQUENCY / "read.py"))
C = run_path(str(FREQUENCY.parent / "clocks" / "read.py"))
X = F["X"]


def date(book, mark):
    """The last 14→11 and first 11→14 on either side suffice."""
    before = bisect_right(book.got[11][14], mark)
    after = bisect_left(book.sent[11][14], mark)
    assert before and after < len(book.sent[11][14])
    lo = book.sent[14][11][before - 1]
    hi = book.got[14][11][after]
    assert lo < hi
    issues = book.ticks[14]
    n = bisect_right(issues, lo)
    assert n == bisect_left(issues, hi)
    ticks = bisect_right(book.sent[14][13], lo)
    assert ticks == bisect_left(book.sent[14][13], hi)
    assert book.bounds(book.bracket(11, mark), 14, issues) == (n, n)
    return n, ticks


def panels():
    runs = marks = 0
    extras = ((13, 37), (20, 37), (23, 37))
    for (flip, cold, rows), direction in zip(
        F["archive"](), (False, True), strict=True
    ):
        assert flip == direction
        slots, h0, lane = X["initial"](1744, flip, cold)
        observed = {}
        for case, row in zip(F["trials"](), rows, strict=True):
            p, one, zero = case
            if p not in F["P"] and p not in extras:
                continue
            (prep, a, b), (setup, trigger, pages, probe), reports = row
            assert case == (tuple(prep), a, b)
            h, turn = h0, lane
            for u, expected in zip(p, setup, strict=True):
                h, turn, raw = X["replay"](h, slots, [u], turn)
                assert raw == expected
            end, turn = F["replay"](h, slots, turn, one, zero, trigger, pages)
            assert h == end and probe == X["replay"](end, slots, [26], turn)[2]
            q = F["price"](end)
            sent, got = F["measuring"](pages, slots, reports)
            assert [i for _, i in sent] == [i for _, i in got]
            book = C["Books"](slots, pages)
            bounds = [
                book.bounds(book.bracket(11, j), 14, book.sent[14][13]) for j, _ in sent
            ]
            if (one, zero) == (240, 240):
                observed[p] = q, sent, got, bounds
            if p not in F["P"]:
                continue
            runs += 1
            marks += len(sent)
            k = F["P"].index(p)
            assert q == (0, 1, 1, 2, 2, 1, 1)[k]
            assert F["regular"](q, sent, 30) and F["regular"](q, got, 12)
            offsets = ((), (2,), (0,), (0, 2), (0, 2), (0,), (2,))[k]
            assert [date(book, j) for j, _ in sent] == [
                (12 * r + 2 + 3 * t, 4 * r + t) for r in range(10, 14) for t in offsets
            ]
            assert [a for a, _ in sent] == [
                30 * r + t for r in range(10, 14) for t in F["TARGET"][k][0]
            ]
            assert [a for a, _ in got] == [
                12 * r + t for r in range(10, 14) for t in F["TARGET"][k][1]
            ]
            assert all(x == y for x, y in bounds)
            assert all(q * (v - u) == 4 for (u, _), (v, _) in pairwise(bounds))

        b, both = observed[37,], observed[34, 37]
        q, sent, got, windows = observed[13, 37]
        assert (q, sent, got) == b[:3]
        assert windows == [(4 * r, 4 * r + 1) for r in range(10, 14)]
        q, sent, got, windows = observed[20, 37]
        assert (q, sent, windows) == (both[0], both[1], both[3])
        assert [a for a, _ in got] == [
            12 * r + t for r in range(10, 14) for t in (1, 8)
        ]
        assert observed[23, 37] == (2, *b[1:])
    assert (runs, marks) == (42, 192)
    print(runs, "releases,", marks, "marks and three controls in both priorities")


def cycles():
    """All phases, including both cycles for the second grant at 37."""
    slots, h, _ = X["initial"](1744, False, C["R"]["archive"]()[0][2])
    price = C["R"]["prices"](h, slots)
    graph = C["C"]["census"](h, slots)
    seen = set()
    totals = Counter()
    for start in graph:
        if start in seen:
            continue
        path = []
        key = start
        for _ in range(14):
            path.append(key)
            key = graph[key][0]
        if key != start:
            continue
        assert len(set(path)) == 14
        seen.update(path)
        label = start[-2]
        totals[label] += 1
        q = price[label]
        for flip in (False, True):
            for state in path:
                book = C["repeated"](state, [sorted(s, reverse=flip) for s in slots])
                dates = [date(book, j) for j in book.scan(30, 60)]
                assert len(dates) == q
                assert len(book.ticks[14]) == 36 and len(book.sent[14][13]) == 12
                if q:
                    n, t = dates[0]
                    for (i, u), (j, v) in pairwise(dates + [(n + 12, t + 4)]):
                        assert q * (j - i) == 12 and q * (v - u) == 4
    assert len(graph) == 4363 and totals == Counter(
        ["", "A", "B", "AA", "BB", "BB", "AB"]
    )
    print("All 14 origins and both priorities on cycles", totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    panels()
    cycles()
