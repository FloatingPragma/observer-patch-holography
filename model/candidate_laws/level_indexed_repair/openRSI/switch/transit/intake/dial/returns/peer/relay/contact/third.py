"""Compare the short-wait equations with pairs of longer waits on four purchases."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
W = run_path(str(HERE / "waiting.py"))
N = run_path(str(HERE / "neighbour.py"))
KEYS = {"base", "33", "54", "75"}


def three(edges, short, target):
    groups = defaultdict(list)
    for e in edges:
        if len(e[-1]) == 2:
            groups[W["kind"](e)].append(e)

    # Subtract the first delay from the second in each comparison.
    d = {e[0][1]: e for e in groups[46, 71, 3, (96, 100)]}
    assert [d[i][1][1] for i in (107, 126, 129, 145)] == [70, 85, 88, 100]
    total = {}
    basis = short.copy()
    for factor, i, j in ((423, 107, 129), (4, 107, 145), (526, 126, 145)):
        row = W["compare"](d[i], d[j])
        assert W["reduce"](row, basis)
        W["pivot"](row, basis)
        total = W["plus"](total, row, factor)
    assert W["reduce"](total, short) == {x: 19 * v for x, v in target.items()}

    # Eliminate the short comparisons once. Only the remaining rows matter.
    options = [
        W["reduce"](W["compare"](e, f), short)
        for group in groups.values()
        for e, f in combinations(group, 2)
    ]

    def forces(rows):
        basis = {}
        for row in rows:
            W["pivot"](row, basis)
        return not W["reduce"](target, basis)

    assert len(options) == 38
    assert not any(forces(pair) for pair in combinations(options, 2))
    assert sum(forces(rows) for rows in combinations(options, 3)) == 31


def check(k, w, r):
    z = W["Z"]
    assert z["P"]["read"](w, r) == ((20, 29), (23, 31), (35, 46))
    assert z["PATHS"]["lengths"](w) == ((4, 26, 30),) * 2
    edges = W["arrows"](w, r, W["READERS"])
    assert len(edges) == 540 and all(len(e[-1]) <= 2 for e in edges)
    days = z["existence"](w, r, [(x, y) for x, y, _, _ in edges], "168", W["READERS"])
    for form in (W["A"], W["B"]):
        a, b, c = (days[x] for x in sorted(form))
        assert (b - a, c - b) == (4, 26)
    short = [e for e in edges if len(e[-1]) <= 1]
    basis = W["build"](short)
    assert len(short) == (524 if k == "75" else 526)
    target = W["reduce"](W["B"], basis)
    assert W["reduce"](W["A"], basis) == target
    assert bool(target) == (k == "75")
    if target:
        three(edges, basis, target)

    # The change in the four-prefix dates does not change the six C windows.
    before = N["order"](w, r["sink"])
    assert [N["brackets"](before, x) for x in N["SIX"]] == [
        (1, 2),
        (1, 4),
        (3, 4),
        (3, 5),
        (7, 9),
        (7, 10),
    ]
    dates = N["calendar"](w, r, 46)
    assert N["respects"](before, dates)
    assert [dates[x] for x in ("B2", "B3", "B5")] == [1904, 2712, 4562]
    assert "B5" in before["C5"]
    six = {x: dates[x] for x in N["SIX"]}
    assert N["spread"](before, six) == (F(2134 if k == "base" else 2248, 3), 808)
    print(k, len(short), "short comparisons force both ratios:", not target)
    return (
        w[170][:36],
        w[131][:45],
        w[215][:21],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    words = {k: check(k, w, r) for k, w, r, _ in R["books"](False, KEYS)}
    assert words.keys() == KEYS and len(set(words.values())) == 1
