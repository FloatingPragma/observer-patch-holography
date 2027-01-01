"""Infer the three transverse work readings from the radial ones at 18."""

from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "patch.py"))
CENTER, AXES = P["CENTER"], P["AXES"]
PAIRS = tuple(combinations(range(3), 2))


def issues(sales, reader, donor, q):
    row = sales[str(donor)]
    assert row["grant"][::2] == [donor, q]
    word = bytes.fromhex(row["books"][str(reader)])
    assert all(op < 6 for op in word)
    paid = [word.count(op) for op in range(3)]
    assert paid == row["counts"][str(reader)]
    return sum(paid)


def squared(sales, a, b, q):
    direct = issues(sales, a, a, q) + issues(sales, b, b, q)
    crossed = issues(sales, a, b, q) + issues(sales, b, a, q)
    return Q(direct - crossed, 3*q)


def forecast(radial):
    assert len(radial) == 3
    c = [[Q(0)]*3 for _ in range(3)]
    for i, r in enumerate(radial):
        c[i][i] = r
    for i, j in PAIRS:
        k = 3-i-j
        c[i][j] = c[j][i] = (1-radial[i]-radial[j]+radial[k])/2
    assert all(sum(row) == 1 for row in c)
    return c


def comparison(sales, q):
    r = [squared(sales, CENTER, i, q) for i in AXES]
    c = forecast(r)
    # Only now consult issues at one neighbour on another neighbour's grant.
    errors = []
    for i, j in PAIRS:
        survey = squared(sales, AXES[i], AXES[j], q)
        prediction = r[i]+r[j]-2*c[i][j]
        errors.append(3*q*(survey-prediction))
    return c, tuple(errors)


def positive_gap(high, low):
    # The difference kills (1,1,1), so it suffices to take the leading block.
    gap = [[high[i][j]-low[i][j] for j in range(3)] for i in range(3)]
    assert all(sum(row) == 0 for row in gap)
    assert all(gap[i][j] == gap[j][i] for i, j in PAIRS)
    return gap[0][0] > 0 and gap[0][0]*gap[1][1] > gap[0][1]**2


def check():
    data = json.loads(gzip.decompress((HERE / "sky.json.gz").read_bytes()))
    low, high = P["check"]()
    for q, left, right in ((40, (7, -6, -2), (7, -6, -2)),
                           (720, (-2, 6, 2), (2, 5, 4)),
                           (2880, (-1, 0, 1), (0, 1, 1))):
        common = []
        for name in (P["LEFT"], P["RIGHT"], P["ROUTED"]):
            c, errors = comparison(data["cases"][name]["sales"][str(q)], q)
            assert errors == (right if name == P["RIGHT"] else left)
            assert P["positive"](c)
            if q == 40:
                assert c[0][0] < low[0][0]
            else:
                assert positive_gap(c, low) and positive_gap(high, c)
            common.append(c)
        assert common[0] == common[2]
        assert (common[0] == common[1]) == (q != 720)
        if q == 2880:
            assert [[x*6*q for x in row] for row in common[0]] == [
                [11908, 2920, 2452], [2920, 11438, 2922], [2452, 2922, 11906]]
            assert max(map(abs, left+right)) / Q(6*q) < Q(1,5000)
        print("Budget, transverse errors in 1/(3q) units", q, left, right)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
