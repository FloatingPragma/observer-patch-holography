"""Compare the middle reading on both sides of two successive contacts."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
Z = R["Z"]
W = run_path(str(HERE / "waiting.py"))
STOPS = {69: (59, 62, 84), 96: (53, 58, 79), 131: (29, 31, 46), 170: (20, 23, 35)}
ENTRIES = {69: (25, 32, 76), 96: (22, 31, 73), 131: (10, 15, 45), 170: (6, 12, 36)}


def entries(w, r, u, stops):
    dates = [i + 1 for i, (inc, _) in enumerate(w[u]) if inc]
    return tuple(dates[c - r["start"][str(u)][0] - 1] for c in stops)


def interval(w, r, u, stops):
    def q(t):
        a, b, c = t
        return F(c - b, b - a)

    return tuple(sorted((q(stops), q(entries(w, r, u, stops)))))


def far(w, r):
    es = W["arrows"](w, r, W["READERS"])
    basis = W["build"]([e for e in es if len(e[3]) < 2])

    def reduced(u):
        assert entries(w, r, u, STOPS[u]) == ENTRIES[u]
        return tuple(
            W["reduce"](W["equation"]((u, a), (u, b)), basis)
            for a, b in pairwise(STOPS[u])
        )

    assert reduced(96) == reduced(170) == reduced(131) == reduced(69)
    for x, y, i, tail in ((53, 59, 1, (98,)), (58, 62, 3, ()), (79, 84, 3, ())):
        assert ((96, x), (69, y), i, tail) in es


def transfer(w, r):
    a, b = zip(*Z["P"]["read"](w, r))
    es = W["arrows"](w, r, {96, 131, 170})

    # Use only a first issue whose receipt is itself an intake close.
    def triplet(u, v, stops):
        out = {x[1]: y[1] for x, y, i, t in es if (x[0], y[0], i, t) == (u, v, 1, ())}
        return tuple(out.get(s) for s in stops)

    assert triplet(170, 131, a) == b
    c = triplet(131, 96, b)
    if None in c:
        return None
    assert c in ((53, 58, 79), (54, 58, 79))
    return tuple(interval(w, r, u, t) for u, t in ((170, a), (131, b), (96, c)))


def phase(q):
    return 1 / (1 + F(q))


def check(paired):
    out = Counter()
    for k, w, r, _ in R["books"](paired):
        if Z["stops"](w, r) != "111":
            continue
        if not paired and k in {"base", "75", "33", "54"}:
            far(w, r)
        out[transfer(w, r)] += 1
    types = [
        ((4, 4), (6, F(15, 2)), (F(21, 5), F(14, 3))),
        ((4, 4), (F(31, 5), 8), (F(21, 5), F(43, 9))),
        ((4, 4), (F(31, 5), 8), (F(21, 4), F(43, 7))),
    ]
    assert [out[t] for t in types + [None]] == (
        [127, 9, 2, 10] if paired else [129, 8, 2, 9]
    )
    assert sum(out.values()) == 148
    for (a, b, c), expected in zip(
        types, (F(4, 119), F(4, 117), F(1, 900)), strict=True
    ):
        assert phase(a[1]) - phase(b[0]) >= F(2, 35)
        assert phase(c[1]) - phase(b[0]) == expected
        assert phase(a[1]) - phase(c[0]) >= F(1, 130)
        print(paired, out[a, b, c], expected, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(False)
    check(True)
