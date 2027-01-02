"""Two stations, separate origins and an unknown relative rate per purchase."""
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "records.py"))
PAST = run_path(str(SOURCE["SHELLS"] / "two_returns.py"))["past"]
DIGEST = "686cba2615f1bc654d3f07f2458f16024447fb02fe9fffe3ac120a34a79f0fc7"


def check_weights():
    doors = SOURCE["A"]["D"]
    for end, row in (
        (19, (153, 69, 27, 12, 9, 12, 27, 3)),
        (40, (3, 9, 12, 27, 69, 27, 12, 153)),
    ):
        weights = dict(zip(doors, row, strict=True))
        err = 0
        for u, adj in doors.items():
            contacts = [v for v in adj if v]
            assert all(u in doors[v] for v in contacts)
            assert 3 * weights[u] - sum(weights[v] for v in contacts) == 390 * (u == end)
            err += 2 * len(contacts) * weights[u]
        assert Q(err, 390) == Q(14, 5)


def links(words, rev, raw):
    """Check both latest marks by reachability. Retain the raw differences."""
    books, latest = PAST(words, rev)
    sides = []
    for side, u in enumerate((19, 40)):
        series = [v - (122 - side) for v in raw[side]]
        assert series[0] == -1 and series == sorted(series)
        past = [latest[u, i][1 - side] for i, peer in enumerate(books[u], 1) if peer > 0]
        assert past == [max(0, v) for v in series]
        sides.append([None] + series)
    return sides


def witness(x, y, n):
    # A row (i, x_i, j, y_j) identifies two local dates. The first
    # list needs date X > date Y. The second list needs date X < date Y.
    a = [10, 3 * n // 5 - 2, len(x) - 13]
    b = [7, 3 * n // 5 - 5, len(y) - 13]
    assert min(x[i] for i in a) > 0 and min(y[j] for j in b) > 0
    return ([(i, x[i], x[i], y[x[i]]) for i in a],
            [(y[j], x[y[j]], j, y[j]) for j in b])


def bounds(rows, t, error=0):
    """Necessary bounds on gain allowing absolute error on each converted date."""
    lower, upper = [Q(0)], []
    a, b = rows
    for first in a:
        for second in b:
            i, x, j, y = (u - v for u, v in zip(first, second, strict=True))
            d = i + t * x
            r = j + t * y - 4 * error
            if d:
                (lower if d > 0 else upper).append(Q(r, d))
            else:
                assert r < 0
    return max(lower), min(upper)


def fits(x, y, p, q):
    """Try unit gain and equal origins in the coordinates of the proof."""
    return all(p * i + q * k > p * k + q * other[k]
               for own, other in ((x, y), (y, x))
               for i, k in enumerate(own[1:], 1) if k > 0)


def possible(graph, order, dates):
    """Can undated postings be inserted between the specified dates?"""
    floor = {}
    start = min(dates.values()) - 1
    for event in order:
        below = max((floor[p] for p in graph[event]), default=start)
        if event in dates and dates[event] <= below:
            return False
        floor[event] = dates.get(event, below)
    return True


def transfer():
    """Two assignments at 23. Both give exactly the same endpoint dates."""
    conv = run_path(str(HERE / "conversion.py"))
    for n, trials in enumerate(SOURCE["check"](), 1):
        assert conv["local_ratio"](trials, n, 1, 1) == Q(n + 2, n + 4)
    for key, _, *cases in SOURCE["read"]():
        failed = []
        for grants, words, raw in cases:
            rev = key[0]
            books = SOURCE["A"]["P"]["decode"](words, rev)
            graph = SOURCE["A"]["T"]["predecessors"](books)
            order = tuple(TopologicalSorter(graph).static_order())
            shared = {}
            for u, values, start in zip((19, 40), raw, (122, 121), strict=True):
                events = [i for i, v in enumerate(books[u], 1) if v > 0]
                assert events == list(range(1, 2 * len(values), 2))
                for i, mark in enumerate(values, 1):
                    shared[u, 2 * i - 1] = 9 * (i + mark - start)
            signed, relay = {}, {}
            index, now = 0, -37
            row = SOURCE["launches"](books[23])
            for j, step in enumerate(row.steps, 1):
                for v in step:
                    now += 37 if v == 40 else 1
                    index += 1
                    signed[23, index] = now
                relay[23, index] = shared[40, 2 * j - 1] - 4
            if grants[:2] == [5150, 5153] and grants[2] == 0:
                a, b, c = [sum(map(len, row.steps[:i])) for i in (4, 5, 10)]
                for rule, target in ((signed, Q(7, 9)), (relay, Q(1, 6))):
                    va, vb, vc = [rule[23, i] for i in (a, b, c)]
                    assert Q(2 * (vb - va), vc - va) == target
            if grants == [5150, 5153, 1]:
                assert [shared[19, i] for i in (1, 3)] == [0, 27]
                assert [shared[40, i] for i in (1, 3, 5)] == [0, 9, 18]
                assert books[23][:14].count(-40) == 3
                assert books[23][13:15] == [-40, 38]
                assert books[23][6:8] == [38, -40]
                assert 40 in books[23][:6]
                # Reachability from the second receipt at 19 to posting 15.
                assert not possible(graph, order, {(19, 3): 0, (23, 15): 0})
                assert order.index((19, 3)) < order.index((23, 15))
            assert possible(graph, order, shared | relay)
            shifted = {e: v - 17 * (e[0] == 19) for e, v in shared.items()}
            failed.append((not possible(graph, order, shifted | signed),
                           not possible(graph, order, shifted | relay)))
        assert failed == [(False, False)] * 4 + [(True, True), (True, False),
                                                 (True, True), (True, True), (False, False)]


def check():
    check_weights()
    blob = decompress((HERE / "rates.json.gz").read_bytes())
    assert sha256(blob).hexdigest() == DIGEST
    batches = run_path(str(HERE / "acquire.py"))["RATES"]
    results = []
    for group, base in zip(json.loads(blob), SOURCE["read"](), strict=True):
        key, opening, *cases = group
        assert group[:2] == base[:2] and opening[0] == [121, 122]
        assert key == [bool(results), 0, 0, 1, 113, 118]
        assert [tuple(g) for g, _, _ in cases] == batches
        panel = []
        for grants, words, raw in cases:
            SOURCE["replay"](key[0], opening, grants, words, raw)
            x, y = links(words, key[0], raw)
            left, right = grants[4], grants[6]
            n = (left + right) // 5
            assert 130 * (len(x) - 1) == 69 * left + 9 * right
            assert 130 * (len(y) - 1) == 9 * left + 69 * right
            rows = witness(x, y, n)
            assert fits(x, y, 1, 1)
            for p, q in ((20, 19), (79, 77)):
                if left == right:
                    assert fits(x, y, p, q)
                else:
                    for e in (0, 4 if n == 1950 else 10):
                        lo, hi = bounds(rows, Q(q, p), e)
                        assert lo > hi
            panel.append(rows)
        results.append(panel)
    assert len(results) == 2 and results[0] == results[1]
    return results[0][3]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = check()
    transfer()
    print("All 12 purchases. Six comparisons at grants 15600 and 3900", rows)
    for t in (Q(19, 20), Q(77, 79), Q(1)):
        print(t, *bounds(rows, t))
