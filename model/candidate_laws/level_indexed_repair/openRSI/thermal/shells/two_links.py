"""Check the delay obstruction and both one-link controls. See TWO_LINKS.md."""

from collections import Counter
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def graph(s, rev, words):
    pred = {}
    uses = {}
    for u in s["D"]:
        seen = Counter()
        for i, code in enumerate(s["event"](words, u), 1):
            p = (u, i)
            pred[p] = [(u, i - 1)] if i > 1 else []
            if code < 3:
                dest = s["D"][u][code]
                if dest == 0:
                    continue
                edge = (u, dest)
            else:
                edge = (s["W"]["SLOTS"][rev, u][code - 3], u)
            seen[edge] += 1
            uses.setdefault(edge, {}).setdefault(seen[edge], {})[u] = p
    for (u, v), items in uses.items():
        for post in items.values():
            pred[post[v]].append(post[u])
    order = tuple(TopologicalSorter(pred).static_order())
    return pred, uses, order


def path(pred, order, first, last, route):
    # Follow local postings and matched payments in order along the named route.
    path = {first: 0}
    for p in order:
        u = p[0]
        for prev in pred[p]:
            if prev not in path:
                continue
            j = path[prev] + int(u != prev[0])
            if j < len(route) and route[j] == u:
                path[p] = j
    assert path[last] == len(route) - 1


def control(pred, uses, order, raw, r, case, w):
    # Comparison dates multiplied by 10B. Set 40's offset to +1.
    A, B = 20 * 198 + 19 * r, 20 * r + 19 * 198

    # Three Bernstein coefficients for u=20(1-c) in [0,1].
    # The constant, middle and terminal values are multiplied by 2.
    def poly(a, b, c, d):
        return (2 * a * c, a * d + b * c, 2 * b * d)[w]

    P = 20 * (198 + r)

    def left(i, m):
        return poly(20 * (i + m), 20 * i + 19 * m, P, B)

    def right(i, m):
        return poly(20 * (i + m), 20 * i + 19 * m, P, A)

    Q = poly(1, 1, P, B)
    anchors = {}
    q = left(59, r - 113) - right(r - 110, 56)
    p0 = left(200, r - 2) - right(r + 1, 197)
    assert 0 <= p0 <= q and q - p0 == (111 * 198 - 141 * r) * (0, 40, 78)[w]
    for u, other, marks in [(19, 8, raw[0]), (40, 23, raw[1])]:
        for i, m in enumerate(marks, 1):
            t = 10 * (left(i, m) if u == 19 else right(i, m) + Q)
            a = uses[other, u][i]
            assert a[u] == (u, 2 * i - 1)
            anchors[a[u]] = (t, t)
            if case in (19, 40):
                if case != u:
                    continue
                anchors[a[other]] = (t - 99 * Q,) * 2
                if i % 3 == (2 if u == 19 else 1):
                    h = uses[u, other][(i + 2) // 3]
                    assert h[u] == (u, 2 * i)
                    anchors[h[u]] = (t + Q,) * 2
                    anchors[h[other]] = (t + 100 * Q,) * 2
            elif u == 19:
                anchors[a[other]] = (
                    t - 10 * (2 * Q + q),
                    t - 10 * (2 * Q + (p0 if case == 1 else q)),
                )
            else:
                anchors[a[other]] = (
                    t - 10 * (3 * Q + (q - p0 if case == 2 else 0)),
                    t - 30 * Q,
                )
    latest = {}
    strict = case in (19, 40) and w == 2
    for p in order:
        low = max((latest[j] for j in pred[p]), default=-310 * Q)
        if p in anchors:
            lo, hi = anchors[p]
            assert lo <= hi and (low < hi if strict else low <= hi), (case, p, low, hi)
            low = max(low, lo)
        latest[p] = low
    assert max(latest.values()) < 10 * poly(P - 31, A - 31, P, B)


def check(directory=HERE):
    s = run_path(str(directory / "seven.py"))
    data = s["S"]["T"]["READ"](directory / "seven.json.gz", s["DIGEST"])
    assert [key for key, *_ in data] == [
        [rev, 0, 0, 0, 113, 118] for rev in (False, True)
    ]
    for (rev, *_), *rows in data:
        assert len(rows) == 7
        for n, ((_, start, *laps), _) in enumerate(rows, 1):
            r = 150 if n == 1 else 147 if n < 4 else 144
            assert start == [121, 122] and len(laps) == 104
            worlds = []
            for h, (words, marks) in enumerate(laps):
                assert words == laps[0][0] and tuple(map(len, marks)) == (198, r)
                worlds.append(
                    tuple(
                        tuple(v - start[1 - i] - h * len(marks[1 - i]) for v in row)
                        for i, row in enumerate(marks)
                    )
                )
            assert len(set(worlds[1:])) == 1
            pred, uses, order = graph(s, rev, words)
            assert len(uses[8, 19]) == 198 and len(uses[19, 8]) == 66
            assert len(uses[23, 40]) == r and len(uses[40, 23]) == r // 3
            assert (worlds[0][0][58], worlds[1][0][1]) == (r - 113, -2)
            assert (worlds[0][1][r - 111], worlds[1][1][0]) == (56, -1)
            path(
                pred,
                order,
                uses[8, 19][59][8],
                uses[23, 40][r - 110][23],
                (8, 21, 38, 23),
            )
            path(pred, order, uses[23, 40][1][23], uses[8, 19][2][8], (23, 10, 3, 8))
            for raw in worlds[:2]:
                for case in (19, 40, 1, 2):
                    for w in (0, 1, 2):
                        control(pred, uses, order, raw, r, case, w)
            print(rev, n, r, F((111 * 198 - 141 * r) * 39, 20 * r + 19 * 198))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
