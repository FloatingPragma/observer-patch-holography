"""Constant travel times on completed payouts. See PAYOUT_LAG.md."""

from collections import Counter
from graphlib import TopologicalSorter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def graph(a, opening, rev, n, e, words, raw):
    # Use service steps only to recover each local grouping.
    r = a["start"](opening, rev, n, e)
    posts = {}
    last = {}
    pred = {}
    while any(r.stock.values()):
        before = {u: len(w) for u, w in r.words.items()}
        r.step()
        for u, w in r.words.items():
            if len(w) == before[u]:
                continue
            p = (u, len(w))
            pred[p] = [last[u]] if u in last else []
            last[u] = p
            for j in range(before[u] + 1, len(w) + 1):
                posts[u, j] = p
    assert r.report() == (words, raw)
    uses = {}
    counts = Counter()
    for u, book in a["P"]["decode"](words, rev).items():
        for j, v in enumerate(book, 1):
            if not v:
                continue
            edge = (u, -v) if v < 0 else (v, u)
            counts[u, edge] += 1
            uses.setdefault((*edge, counts[u, edge]), {})[u] = posts[u, j]
    for (u, v, _), nodes in uses.items():
        pred[nodes[v]].append(nodes[u])
    for u, v in ((19, 8), (40, 23)):
        count = 3 * n // 10
        assert counts[u, (u, v)] == count // 3 and counts[u, (v, u)] == count
        for i in range(1, count + 1):
            assert uses[v, u, i][u] == (u, 2 * i - 1)
            if i % 3 == (1 if u == 40 else 2):
                assert uses[u, v, (i + 2) // 3][u] == (u, 2 * i)
    order = list(TopologicalSorter(pred).static_order())
    assert all(
        uses[23, 40, j][23] != uses[40, 23, k][23]
        for j in range(1, 3 * n // 10 + 1)
        for k in range(1, n // 10 + 1)
    )
    return pred, uses, order


def path(pred, order, start, end):
    seen = {start}
    for node in order:
        if any(p in seen for p in pred[node]):
            seen.add(node)
    assert end in seen


def admissible(pred, order, fixed, strict):
    # Greatest earlier prescribed date. Unassigned times admit interpolation.
    latest = {}
    for node in order:
        t = max((latest[p] for p in pred[node] if latest[p] is not None), default=None)
        if node in fixed:
            if t is not None:
                assert t < fixed[node] if strict else t <= fixed[node], (
                    node,
                    t,
                    fixed[node],
                )
            t = fixed[node]
        latest[node] = t


def fit(pred, uses, order, raw, case, q, position):
    # p=4, q endpoints 0 and 4. position=0,1,2 selects lag endpoints and midpoint.
    p = 4
    phase = {
        "third": (p + 2 * q) * position // 2,
        "zero": 0,
        "all": 0,
        "reverse": 0,
        "both": q,
    }[case]
    limit = {
        "third": 3 * (p + q),
        "zero": 2 * p + q,
        "all": p,
        "reverse": p // 2,
        "both": p // 2,
    }[case]
    lag = limit * position // 2
    fixed = {}
    for s, (u, v) in enumerate(((19, 8), (40, 23))):
        for j, m in enumerate(raw[s], 1):
            t = p * j + q * (m - (122 - s)) + s * phase
            pair = uses[v, u, j]
            fixed[pair[u]] = t
            if u == 19 and case != "both":
                continue
            if case in ("third", "zero") and j % 3 != 1:
                continue
            fixed[pair[v]] = t - lag
            if case in ("reverse", "both") and j % 3 == (1 if u == 40 else 2):
                counter = uses[u, v, (j + 2) // 3]
                fixed[counter[u]] = t + p // 2 - lag
                fixed[counter[v]] = t + p // 2
    admissible(pred, order, fixed, position == 1 and (case != "both" or q == 2))


def both_incoming(pred, uses, order, raw, q, la, mu, d):
    # At each price, three independent open coordinates in (0,p). Check all corners and centre.
    p = 2
    phase = 2 * q - p + d - la + mu
    fixed = {}
    for side, (u, v, delay) in enumerate(((19, 8, la), (40, 23, mu))):
        for j, m in enumerate(raw[side], 1):
            t = p * j + q * (m - (122 - side)) + side * phase
            pair = uses[v, u, j]
            fixed[pair[u]] = t
            fixed[pair[v]] = t - delay
    admissible(pred, order, fixed, la == mu == d == 1)


def check(directory=HERE):
    launch = run_path(str(directory / "launch_clock.py"))
    a = launch["A"]
    trials = a["read"]()
    assert [row[0][0] for row in trials] == [False, True]
    for key, opening, *rows in trials:
        rev = key[0]
        assert key[1:] == [0, 0, 1, 113, 118] and opening[0] == [121, 122]
        assert [grant for grant, *_ in rows] == [
            [21, n, 38, n, 10, e] for n in range(40, 121, 20) for e in (0, 1)
        ]
        for (_, n, _, _, _, e), words, raw in rows:
            pred, uses, order = graph(a, opening, rev, n, e, words, raw)
            assert (
                raw[0][0] == 121
                and raw[0][1] == 123
                and raw[1][:4] == [120, 120, 120, 123]
            )
            assert raw[1][::3] == list(range(120, 120 + 3 * n // 10, 3))
            sizes = launch["launches"](words, rev).sizes
            assert sizes[::3] == ("1" * (n // 10) if e else "11" + "21" * (n // 20 - 1))
            path(pred, order, uses[40, 23, 1][23], uses[23, 40, 2][23])
            path(pred, order, uses[8, 19, 2][19], uses[23, 40, 4][23])
            path(pred, order, uses[8, 19, 2][8], uses[23, 40, 3][23])
            path(pred, order, uses[19, 8, 1][8], uses[8, 19, 3][8])
            j = 5 if e else 8
            path(pred, order, uses[23, 40, j][23], uses[8, 19, j][8])
            assert raw[0][2] == 123 and raw[0][j - 1] - raw[1][j - 1] == 3
            for q in (0, 2):
                both_incoming(pred, uses, order, raw, q, 1, 1, 1)
                for la, mu, d in product((0, 2), repeat=3):
                    both_incoming(pred, uses, order, raw, q, la, mu, d)
            for case in ("third", "zero", "all", "reverse", "both"):
                for q in (0, 2, 4):
                    for position in (0, 1, 2):
                        fit(pred, uses, order, raw, case, q, position)
            print(rev, n, e, sizes[::3])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
