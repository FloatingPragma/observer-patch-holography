"""Test one more buyer against the original four, with exact finite-error bounds."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
X, J, D, R = [LAB[k] for k in ("X", "J", "D", "R")]
B = 32670739
SITES = (X, J, D, R, B)
PAIRS = tuple(combinations(SITES, 2))


def distances(h):
    return {(i, j): h[i, i] + h[j, j] - h[i, j] - h[j, i] for i, j in PAIRS}


def gram(squared):
    def d(i, j):
        if i == j:
            return 0
        return squared[i, j] if (i, j) in squared else squared[j, i]

    points = SITES[1:]
    return [[(d(X, i) + d(X, j) - d(i, j))/2 for j in points] for i in points]


def pivots(squared):
    a = gram(squared)
    for k in range(4):
        pivot = a[k][k]
        yield pivot
        if pivot <= 0:
            return
        for i in range(k+1, 4):
            for j in range(k+1, 4):
                a[i][j] -= a[i][k]*a[k][j]/pivot


def moved(squared, pattern, error):
    signs = dict(zip(SITES, (1, *pattern), strict=True))
    return {(i, j): d + error*signs[i]*signs[j] for (i, j), d in squared.items()}


def failures(squared, error):
    # The sign of X is fixed. Global reversal leaves every product unchanged.
    for pattern in product((-1, 1), repeat=4):
        if min(pivots(moved(squared, pattern, error))) <= 0:
            yield pattern


def audit(wide, purchase):
    assert set(wide["ends"]) == set(SITES[:-1])
    panel = dict(wide, ends=[*wide["ends"], B], rows={**wide["rows"], str(B): purchase})
    finite, exact = LAB["METER"]["responses"](panel)
    raw, corrected = distances(finite), distances(exact)
    for d in (raw, corrected):
        height = list(pivots(d))
        assert len(height) == 4 and min(height) > 0
        # Drop only B's perpendicular component. This recovers a genuine
        # rank-three control with all six old distances unchanged.
        flat = {key: value - height[3]*(B in key) for key, value in d.items()}
        assert min(flat.values()) > 0
        assert list(pivots(flat)) == [*height[:3], 0]
    assert all(value >= 0 for row in gram(corrected) for value in row)
    delta = max(abs(raw[key] - corrected[key]) for key in PAIRS)
    assert delta < F(5, 57)
    return raw, corrected, delta


def panels():
    archive = LAB["load"](HERE.parent / "books.json.gz")
    added = LAB["load"](HERE / "books.json.gz")
    assert set(archive) == set(added) and len(archive) == 8
    for name, row in archive.items():
        assert set(row["panels"]) == set(added[name]) and len(added[name]) == 7
        for cut, panel in row["panels"].items():
            yield audit(panel["surveys"]["2"], added[name][cut])


def check():
    rows = list(panels())
    assert len(rows) == 56 and max(row[2] for row in rows) == F(5, 2016)
    raw = {tuple(row[0].items()) for row in rows}
    corrected = {tuple(row[1].items()) for row in rows}
    assert len(raw) == 13 and len(corrected) == 1
    d = dict(next(iter(corrected)))
    assert gram(d) == [
        [F(i, 21) for i in row] for row in
        ((13, 4, 4, 9), (4, 13, 4, 6), (4, 4, 13, 6), (9, 6, 6, 17))
    ]
    assert list(pivots(d))[-1] == F(4, 9)
    worst = (-1, -1, -1, 1)
    # The determinant is at most quartic in the change. Five distinct
    # positive-definite evaluations certify the polynomial identically.
    for j in range(5):
        e = F(j, 40)
        values = list(pivots(moved(d, worst, e)))
        assert len(values) == 4 and min(values) > 0
        assert prod(values) == (3*e+2)*(7*e+6)*(16-116*e-133*e**2)/2352
    for tables, low, high in ((corrected, 12111, 12112), (raw, 12089, 12121)):
        for table in tables:
            assert not list(failures(dict(table), F(low, 100000)))
            assert list(failures(dict(table), F(high, 100000))) == [worst]
    return len(rows), len(raw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "five-buyer cuts and distinct finite tables")
