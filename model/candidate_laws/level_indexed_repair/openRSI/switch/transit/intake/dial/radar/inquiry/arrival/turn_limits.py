"""Exact infimum for the two-link receipt windows with independent turn tables."""

from fractions import Fraction as F
from itertools import combinations, pairwise
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "turnaround.py"))["LAB"]
P = run_path(str(LAB / "phase_clock.py"))
PIVOTS = (129, 141, 153, 165, 177, 189, 201, 213, 225, 233)
LO = F(112153341053, 10**11)
HI = LO + F(1, 10**11)


def residual(r):
    # S(201)+T(201)-1, after eliminating the 131 reading.
    a = prod(v / (v + 7 * r) for v in (53, 45, 37, 29))
    b = a * (1 + 7 * r / 38) - (7 * r / 38) * (1 + 6 * r / 61)
    tail = b * 61 / (61 + 7 * r)
    head = prod(v / (v + u * r) for v, u in ((47, 7), (55, 7), (63, 5)))
    return tail + head - 1


def limits(r):
    # Limiting dates at 38, with T(129)=0, T(233)=1.
    t = {129: F(0), 233: F(1)}
    for i, v in enumerate((61, 53, 45, 37, 29)):
        t[PIVOTS[i + 1]] = 1 - (1 - t[PIVOTS[i]]) * v / (v + 7 * r)
    t[131] = t[141] / 7
    for i, v in ((8, 63), (7, 55), (6, 47)):
        t[PIVOTS[i]] = t[PIVOTS[i + 1]] * v / (v + (5 if i == 8 else 7) * r)
    return t


def check():
    rows = P["table"](P["records"]())
    assert set(rows) == set(range(17)) and P["ENTRIES"] == PIVOTS
    assert residual(LO) > 0 > residual(HI)
    # Coefficient of S(141) stays positive throughout the rational bracket.
    assert prod(v / (v + 7 * HI) for v in (53, 45, 37, 29)) > (7 * HI / 38) * (
        1 + 6 * HI / 61
    )
    t0, t1 = limits(LO), limits(HI)
    # The dates through 189 increase, the ones from 201 decrease.
    dates = {j: tuple(sorted((t0[j], t1[j]))) for j in t0}
    minima = {}
    equal_lo, equal_hi = {}, {}
    for i, (a, b) in enumerate(pairwise(PIVOTS)):
        s = 2 * i
        equal_hi[s, a, b] = 7 if i < 8 else 5
        if i < 5:
            u, v, d = b, 233, 61 - 8 * i
        elif i == 5:
            u, v, d = 131, 189, 38
        else:
            u, v, d = 129, a, 8 * i - 1
        equal_lo[s, u, v] = d
        minima[s] = ((dates[v][0] - dates[u][1]) / d, (dates[v][1] - dates[u][0]) / d)
    equal_hi[0, 131, 141] = 6
    fill = json.loads((HERE / "turn_limits.json").read_text())
    for j, value in fill["dates"].items():
        assert int(j) not in dates
        dates[int(j)] = (F(value, 10**7),) * 2
    for i, value in enumerate(fill["odd_minima"]):
        minima[2 * i + 1] = (F(value, 10**7),) * 2
    assert set(minima) == set(rows) and len(dates) == 80
    assert all(dates[u][1] < dates[v][0] for u, v in pairwise(sorted(dates)))
    # Equality cases are identities by construction at a zero of residual.
    # Prove strict slack elsewhere by enclosing every unknown in its interval.
    checks = 0
    for s, marks in rows.items():
        assert marks.keys() == dates.keys()
        lo, hi = minima[s]
        assert 0 < lo <= hi
        for a, b in combinations(sorted(dates), 2):
            k = marks[b] - marks[a]
            assert k > 0
            key = (s, a, b)
            if key in equal_lo:
                assert equal_lo.pop(key) == k - 1
            else:
                assert dates[b][0] - dates[a][1] > (k - 1) * hi
            if key in equal_hi:
                assert equal_hi.pop(key) == k + 1
            else:
                assert dates[b][1] - dates[a][0] < (k + 1) * LO * lo
            checks += 1
    assert not equal_lo and not equal_hi and checks == 53720
    print("Strict infimum between", float(LO), float(HI), "on", checks, "receipt pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
