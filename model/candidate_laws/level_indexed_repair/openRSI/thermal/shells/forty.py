"""Compare both receipt clocks with every dated entry of 10 on opening 1486."""

from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
LEAVES = (19, 40)


def project(books):
    """Keep the latest comparable reading of each clock on the eight-book order."""
    graph, order = P["graph"](books)
    past = {}
    marks = {u: [] for u in LEAVES}
    edges = set()
    for event in order:
        u, k = event
        last = {}
        for pred in graph[event]:
            for v, j in past[pred].items():
                last[v] = max(last.get(v, 0), j)
        if u == 10 or (u in LEAVES and books[u][k - 1] > 0):
            if u in LEAVES:
                marks[u].append(last.get(59 - u, 0))
            i = k if u == 10 else len(marks[u])
            edges.update(((v, j), (u, i)) for v, j in last.items())
            last[u] = i
        past[event] = last
    return marks, edges


def dates(marks, delta):
    """A common rule scaled by g at 19, or a separate-price control at None."""
    if delta is None:
        prices = {
            19: {0: Q(121, 10), 3: Q(77, 4), 4: Q(1, 10)},
            40: {0: Q(83, 10), 2: Q(259, 20), 3: Q(83, 10)},
        }
        first, denominator = Q(244, 5), 1
    else:
        Y, X = Q(74, 9) + delta, Q(77, 9) - 7 * delta
        denominator = 2 * Y + 4 * X
        g = (101 + 2 * delta) / denominator
        prices = {
            19: {0: g * Y, 3: g * X, 4: delta},
            40: {0: Y, 2: Q(125, 9) - 6 * delta, 3: X},
        }
        first = 49 - 2 * delta
    t = {(10, i): i for i in range(1, 186)}
    for u in LEAVES:
        gaps = (prices[u][b - a] for a, b in pairwise(marks[u]))
        values = accumulate(gaps, initial=first if u == 19 else 5)
        t.update({(u, i): a for i, a in enumerate(values, 1)})
    cost = (t[19, 10] - t[19, 1]) * Q(184, 185)
    return t, denominator, cost


def chamber(marks, edges):
    # Multiply every slack by the common positive denominator. These polynomials
    # have degree at most two. Check their Bernstein coefficients on [0, .01].
    polynomials = []
    for d in (Q(0), Q(1, 200), Q(1, 100)):
        t, den, cost = dates(marks, d)
        assert den > 0
        polynomials.append({e: den * (t[e[1]] - t[e[0]]) for e in edges})
        if not d:
            assert cost == Q(1410061, 10545)
        else:
            assert Q(1410061, 10545) < cost < 134
    left, mid, right = polynomials
    for e in edges:
        assert left[e] >= 0 and right[e] > 0
        assert 4 * mid[e] >= left[e] + right[e]
    t, _, cost = dates(marks, None)
    assert all(t[a] < t[b] for a, b in edges)
    assert cost == Q(122038, 925) < 132


def contrast():
    T = P["T"]
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](P["E"]["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = Counter()
    for record, q in zip(panel, drives, strict=True):
        if record[2] != record[3]:
            continue
        rev = int(record[0])
        w = T["decode"](record, q[3])
        labels = P["E"]["read"](w[10])
        assert len(labels) == 185 and labels[0] not in labels[1:]
        marks, edges = project(w)
        assert marks[19] == [0, 4, 4, 7, 10, 10, 13, 16, 16, 19]
        assert marks[40] == [0] * 6 + [2] * 7 + [5] * 7 + [8] * 2
        assert {
            ((19, 2), (10, 49 + rev)),
            ((10, 150), (19, 8)),
            ((10, 2), (40, 1)),
            ((40, 7), (10, 61 - rev)),
            ((10, 159), (40, 19)),
            ((40, 22), (10, 184)),
        } <= edges
        chamber(marks, edges)
        counts[rev] += 1
    assert counts == {0: 72, 1: 72}
    print("104 comparisons by priority", dict(counts))


def balanced():
    W = P["W"]
    rows = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    count = Counter()
    for key, opening, *cases in rows:
        start = opening[0]
        for (u, x, v, y), words, raw in cases:
            if x != 40 or y != 40:
                continue
            books = P["B"]["P"]["decode"](words, key[0])
            marks, _ = project(books)
            local = [[m - start[1 - k] for m in row] for k, row in enumerate(raw)]
            assert [marks[t] for t in LEAVES] == [
                [max(0, v) for v in row] for row in local
            ]
            assert local[0][1] == 1 and local[1][9] == 8
            assert local[1][:10] == [-1] * 3 + [2] * 3 + [5] * 3 + [8]
            assert Counter(b - a for a, b in pairwise(local[0][1:8])) in (
                {0: 4, 3: 2},
                {0: 5, 3: 1},
            )
            count[key[0], u, v] += 1
    assert len(count) == 8 and set(count.values()) == {1}
    print("40 + 40 enclosures", sum(count.values()))


def check():
    contrast()
    balanced()
    r = Q(77, 74)
    assert 101 * (3 + 5 * r) / (2 + 4 * r) == Q(61307, 456)
    assert Q(61307, 456) * Q(184, 185) == Q(1410061, 10545)
    assert Q(101, 1) / Q(152, 3) == Q(303, 152)
    # Even one priority suffices, using a relaxed ratio and lower span.
    r = Q(79, 73)
    assert 100 * (3 + 5 * r) / (2 + 4 * r) * Q(184, 185) > 132
    assert 100 * (5 + r) / (2 + 4 * r) == Q(7400, 77) > 96
    assert 59 + Q(77, 3) < 85
    print("common-price cost infimum", Q(1410061, 10545))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
