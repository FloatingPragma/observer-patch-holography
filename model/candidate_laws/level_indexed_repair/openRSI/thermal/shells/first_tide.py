"""Locate the first differences and compare the two native marks from one cut."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
R, F = P["B"]["P"], P["B"]["F"]
ENDS = (19, 40)
PATHS = ((3, 8, 19), (3, 10, 23, 40))


def first(left, right):
    return next(i for i, (a, b) in enumerate(zip(left, right), 1) if a != b)


def arrivals(w, cut, paths=PATHS):
    # Strictly later issues at every relay, matched by directed ordinal.
    result = []
    for path in paths:
        k = P["T"]["after"](w, path, cut)
        assert k % 2 and w[path[-1]][k - 1] > 0
        result.append((k + 1) // 2)
    return tuple(result)


def joint(w, marks):
    graph, order = P["graph"](w)
    # Latest two endpoint receipts and latest signed entry of 3 in each past.
    past = {}
    for event in order:
        u, k = event
        seen = [0, 0, 0]
        for pred in graph[event]:
            seen = [max(a, b) for a, b in zip(seen, past[pred], strict=True)]
        if u == 3:
            seen[2] = k
        elif u in ENDS and w[u][k - 1] > 0:
            t = ENDS.index(u)
            assert k % 2 and seen[1 - t] == marks[t][k // 2]
            seen[t] += 1
        past[event] = seen
    # Last receipt before the first issue with both receipt 96s in the past.
    n = next(
        k for k, v in enumerate(w[3][1:], 1) if v <= 0 and min(past[3, k][:2]) >= 96
    )
    assert w[3][n - 1] > 0
    latest = tuple(past[3, n][:2])
    received = arrivals(w, n)
    for t, (u, i) in enumerate(zip(ENDS, received, strict=True)):
        assert past[u, 2 * i - 1][2] >= n > past[u, 2 * i - 3][2]
        assert marks[t][i - 1] == latest[1 - t]
    return n, latest, received


def check():
    priorities = []
    for key, *rows in F["read"]():
        if key[3] != 0:
            continue
        rev = key[0]
        priorities.append(rev)
        assert key == [rev, 0, 0, 0, 113, 118]
        books, words, marks = {}, {}, {}
        for x in (312, 416, 520, 624, 728):
            grant, start, (raw, front), *_ = rows[x // 104]
            assert grant == [3, x, 10, 1040 - x]
            words[x], marks[x] = raw, F["clip"](front, start)
            w = books[x] = R["decode"](raw, rev)
            assert all(
                w[u][::2] == [v] * len(marks[x][t]) and max(w[u][1::2]) <= 0
                for t, (u, v) in enumerate(((19, 8), (40, 23)))
            )
            # Retrospective rule on the five grants. A receipt at 899 and
            # an issue at 909 name the outer two, respectively.
            left, right = w[3][898] > 0, w[3][908] <= 0
            assert (left, right) == (x == 312, x == 728)
            assert tuple(row[95] for row in marks[x]) == (94 + 3 * left, 92 + 3 * right)
            assert arrivals(w, 899) == (94, 94)
            if not left:
                assert arrivals(w, 909) == (95, 95)
            observed = joint(w, marks[x])
            assert observed == {
                312: (960, (98, 103), (99, 106)),
                728: (971, (101, 97), (102, 99)),
            }.get(x, (950, (98, 97), (99, 99)))
            print(
                "reverse", rev, "X", x, "joint cut, latest marks and arrivals", observed
            )
        for a, b, split, local, at3 in (
            (312, 728, 94, (96, 96), 899),
            (312, 520, 94, (96, 97), 899),
            (520, 728, 95, (98, 96), 909),
            (416, 624, 125, (127, 126), 1201),
        ):
            common = R["common_past"](words[a], words[b], rev)
            assert all(len(common[u]) == 2 * (split - 1) for u in ENDS)
            for i in (0, 7):
                arow, brow = words[a][i], words[b][i]
                assert arow.startswith(brow) or brow.startswith(arow)
            assert (
                tuple(first(g, h) for g, h in zip(marks[a], marks[b], strict=True))
                == local
            )
            assert first(books[a][3], books[b][3]) == at3
            for x in (a, b):
                hit = arrivals(books[x], at3)
                if at3 == 1201:
                    assert first(books[a][10], books[b][10]) == 1200 + rev
                    assert arrivals(books[x], 1200 + rev, ((10, 23, 40),)) == (125,)
                    assert hit == (125, 126 if x == 416 else 125)
                else:
                    assert hit == (split, split)
        for a, b, lower in ((312, 728, Q(2, 13)), (416, 624, Q(1, 13))):
            na, ma = map(len, marks[a])
            nb, mb = map(len, marks[b])
            C = Q(ma * nb, na * mb)
            assert C == ((1 + lower) / (1 - lower)) ** 2
            print("X", a, b, "required C", C, "worst relative error at least", lower)
    assert priorities == [False, True]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
