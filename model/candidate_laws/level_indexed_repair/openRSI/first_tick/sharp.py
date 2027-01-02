"""Rational checks for the dimension bound and the binary book at 19."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "check.py"))
complexity, cap = proof["complexity"], proof["cap"]


def inequalities():
    def exp_lower(x):
        return sum(x**j / factorial(j) for j in range(9))

    assert 1 / exp_lower(Q(1)) < Q(37, 100)
    for b, bound in [(Q(1, 4), cap(2)), (Q(37, 100), cap(3))]:
        for left, r, t in [
            (0, Q(11, 20), 0),
            (Q(11, 20), Q(2, 3), Q(2, 5)),
            (Q(2, 3), Q(3, 4), Q(1, 2)),
            (Q(3, 4), 1, Q(2, 3)),
        ]:
            if t:
                assert left * exp_lower(1 - t) > 1
            slope, curvature = 1 - t * left, 1 - t - b * (r - t)
            assert curvature > 0
            x = min(1, slope / (2 * curvature))
            assert slope * x - curvature * x * x <= bound
    assert Q(3, 5) / exp_lower(Q(1, 3)) < Q(9, 20) < cap(3) / (1 - cap(3))
    assert Q(49, 160) < cap(3)


def classify(d, w):
    marker = "0" * (d - 1) + "1"
    if marker not in w:
        return 0
    if "0" + marker in w:
        return 1
    if w.startswith(marker):
        if complexity(w) > d:
            return 2
    for r in range(d - 1):
        if "1" + marker + "0" * r + "1" in w:
            return 3
        if "1" + "0" * r + "1" + marker in w:
            return 4
    if marker + "0" * d in w:
        return 5
    return 6


def shared_switch():
    """Two waits sharing an output. Check the small table and endpoint controls."""
    for m, bound in enumerate(
        [Q(4, 27), Q(3, 16), Q(21, 100), Q(1, 4), Q(1, 4), Q(1, 4), Q(3, 11)],
        start=2,
    ):
        assert max(proof["mass"](k, 2) for k in range(1, m)) <= bound
        assert 1 / (4 * (1 - bound)) <= cap(m)
    assert 2 / Q(65, 24) ** 2 < Q(3, 11)
    assert Q(9, 32) < cap(2)
    assert 1 / (4 * Q(65, 24)) < cap(3) ** 2
    for m in range(1, 15):
        for n in range(1, 15):
            assert complexity("0" * m + "1" * n + "0") == m + n
            for end in range(1, 16):
                assert complexity("0" * m + "1" * n + "0" * end) == m + n + int(end > m)
    assert cap(4) == Q(1024, 3125)


def coverage():
    totals = Counter()
    for n in range(2, 14):
        for bits in product("01", repeat=n):
            w = "".join(bits)
            dc = complexity(w)
            for d in range(2, min(8, n) + 1):
                i = classify(d, w)
                if not i:
                    continue
                totals[i] += 1
                assert (i != 6) == (dc > d)
    assert set(totals) == set(range(1, 7))
    print("Gap cases", dict(sorted(totals.items())))


def read():
    book = run_path(str(HERE.parent / "clock/threshold/read.py"))
    f = book["F"]
    rows = (*f["T"]["records"](), *f["C"]["records"](), *f["U"]["records"](f["T"]))
    windows, words = Counter(), Counter()
    for row in rows:
        dates = book["ticks"](row)
        w = "".join(str(int(b == a + 1)) for a, b in zip(dates, dates[1:]))
        i = 20 + 2 * row[1]
        a, b, c, d, e = [j + 1 for j, v in enumerate(w) if v == "1"]
        assert (a, b, c) == (i, i + 1, i + 19)
        r = d - c - 1
        assert r == ((3, 9)[row[4]] if row[4] in (0, 1) else 2 * row[4] - 1)
        window = w[b - 1 : d]
        assert window == "1" + "0" * 17 + "1" + "0" * r + "1"
        assert complexity(window) == 19
        assert classify(18, window) == 3
        assert complexity(w[:a]) == a > 18
        assert len(w) == 100 and a < b and e <= 81
        windows[r] += 1
        words[w] += 1
    assert len(rows) == 704 and len(words) == 14
    assert set(windows) == {3, 5, 7, 9, 11}
    print("Matched windows by shorter gap", dict(sorted(windows.items())))
    print("Full complexities", sorted(complexity(w) for w in words))
    print("Bounds", float(cap(18)), float(cap(18) ** 2))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    inequalities()
    shared_switch()
    coverage()
    read()
