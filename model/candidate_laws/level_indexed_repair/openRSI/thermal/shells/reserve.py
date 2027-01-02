"""Check the delayed admissions, their causal cuts and both registered forecasts."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
F, R, W = P["B"]["F"], P["B"]["P"], P["W"]
DIGEST = "7ae874cb47a7a388ede35bcfa5b60fb6eca28e2dfc2fbb1936a186565da2c087"
MENU = [(x, d, 220) for x in (312, 728) for d in (0, 8, 9)] + [
    (x, d, k) for x in (416, 624) for d, k in ((0, 290), (9, 220), (9, 290))
]


def trigger(row, rev):
    (x, d, k), start, cut, words, marks = row
    assert start == [121, 122]
    # Replay every signed posting and the first boundary at the local trigger.
    # Prior marks never affect payments. Audit the marks separately below.
    opening = (start, [[0, 0]] * 8, W["R"]["S"]["START"][0], 1, [i % 2 for i in W["D"]])
    run = W["Replay"](opening, rev, 3, x - d, 10, 1040 - x)
    for _ in range(3000):
        if run.words[3].count(0) >= k:
            break
        run.step()
    assert cut == list(map(len, run.words.values()))
    run.stock[3] += d
    assert run.finish().report()[0] == words
    books = R["decode"](words, rev)
    donor = books[3][: cut[6]]
    issues = [j for j, v in enumerate(donor, 1) if v <= 0]
    assert len(issues) in (3 * k - 1, 3 * k)
    entry = issues[3 * k - 2]
    assert donor[entry - 1] == -8 and donor[:entry].count(-8) == k
    graph, order = P["graph"](books)
    past = {}
    seen = [0, 0]
    for e in order:
        latest = [0, 0]
        for pred in graph[e]:
            latest = [max(a, b) for a, b in zip(latest, past[pred], strict=True)]
        u, j = e
        if u in (19, 40) and books[u][j - 1] > 0:
            i = int(u == 40)
            assert max(0, marks[i][seen[i]] - start[1 - i]) == latest[1 - i]
            seen[i] += 1
            latest[i] = seen[i]
        past[e] = latest
    assert seen == list(map(len, marks))
    return tuple(past[3, entry])


def split(pair, rev):
    a, b = pair
    same = R["common_past"](a[3], b[3], rev)
    past = tuple(sum(v > 0 for v in same[u]) + 1 for u in (19, 40))
    local = tuple(
        next(i for i, (g, h) in enumerate(zip(r, s), 1) if g != h)
        for r, s in zip(a[4], b[4], strict=True)
    )
    return past, local


def check():
    old = {tuple(key): rows for key, *rows in F["read"]() if not key[3]}
    panel = F["R"]["read"](HERE / "reserve.json.gz", DIGEST)
    assert [key for key, *_ in panel] == [
        [rev, 0, 0, 0, 113, 118] for rev in (False, True)
    ]
    for key, *rows in panel:
        rev = key[0]
        assert [tuple(row[0]) for row in rows] == MENU
        by = {tuple(row[0]): row for row in rows}
        for row in rows:
            (x, d, k), start, _, words, marks = row
            grant, initial, (base, prior), *_ = old[tuple(key)][x // 104]
            assert grant == [3, x, 10, 1040 - x] and start == initial
            assert list(map(len, words)) == list(map(len, base))
            assert (words[0], words[-1]) == (base[0], base[-1])
            unchanged = not d or x in (728, 624) or (x == 416 and k == 220)
            assert (words == base and marks == prior) == unchanged
            # Compare any old marks predating this segment with the original.
            for t, values in enumerate(marks):
                assert all(
                    v == prior[t][i] for i, v in enumerate(values) if v <= start[1 - t]
                )
            past = trigger(row, rev)
            if x in (416, 624) and k == 220:
                assert past == (98, 100)
            assert min(past) >= (93 if k == 220 else 124)
            print("reverse", rev, x, d, k, "past at trigger", past)
        for d, values, local, n in (
            (0, ((213, 213), (213, 213)), (96, 96), 94),
            (8, ((213, 210), (213, 213)), (94, 93), 92),
            (9, ((216, 210), (213, 213)), (93, 93), 91),
        ):
            pair = [by[x, d, 220] for x in (312, 728)]
            assert tuple(tuple(s[92] for s in r[4]) for r in pair) == values
            assert split(pair, rev) == ((n, n), local)
        for d, k in ((0, 290), (9, 220), (9, 290)):
            pair = [by[x, d, k] for x in (416, 624)]
            delayed = d == 9 and k == 290
            assert split(pair, rev) == (
                ((123, 123), (124, 126)) if delayed else ((125, 125), (127, 126))
            )
            assert [s[123] for r in pair for s in r[4]] == [
                246 if delayed else 243,
                243,
                243,
                243,
            ]
            assert [r[4][1][125] for r in pair] == [243, 246]
        assert split([by[416, d, 290] for d in (0, 9)], rev)[1] == (124, 127)
        print("MISS at 40: first difference 126, target by 124")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
