"""Verify the local payment words used in three analytic clock exclusions."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
logs, pairs = C["LOG"], C["PAIRS"]
F, R = 62737, 62742


def counts(u, start, end):
    w = logs[u][start:end]
    return tuple(sum(s == side for s, _, _ in w) for side in ("in", "out"))


def check():
    # Date every entry by its cumulative weight through that very entry.
    assert counts(F, 0, None) == counts(R, 0, None) == (3, 3)
    assert pairs[R, 4] == (F, 5) and pairs[F, 0] == (R, 0)
    assert counts(F, 1, 6) == (2, 3) and counts(R, 1, 5) == (2, 2)
    # Required sum across the two transfers is weight(F_5-F_0)
    # minus weight(R_4-R_0), i.e. w in unnormalized units.
    # Next impose a common transit only. Two ordered issues would force
    # equally ordered arrivals at the three different pairs below.
    targets = {a: b for b, a in pairs.items()}
    assert [targets[63201, i] for i in (1, 2)] == [(63152, 2), (63206, 0)]
    assert [targets[63203, i] for i in (3, 4)] == [(63206, 4), (63156, 4)]
    assert [targets[63159, i] for i in (2, 3)] == [(63156, 3), (63152, 1)]
    assert counts(63152, 0, None) == (3, 0) and counts(63152, 2, 3) == (1, 0)
    assert counts(63206, 0, None) == counts(63156, 0, None) == (2, 3)
    assert counts(63206, 1, 5) == (1, 3) and counts(63156, 4, 5) == (1, 0)
    # With w=1/2 at least one later flight is shorter by over 32/63.
    deficit = Q(2, 3) + Q(3) / (2 + 3 * Q(1, 2))
    assert deficit / 3 == Q(32, 63)
    hold = run_path(str(HERE.parent / "feedback/paired.py"))
    raw = hold["C"]["G"]["load"](HERE.parent / "feedback/marks.json.gz")["437/637"]
    g = hold["local"](raw, 1945)
    rx = hold["local"](raw, 1950)
    assert g[1431] == -1932 and g[1436] == 1950 and g[2140] == -1950
    assert g[:1437].count(1950) == 437 and g[:2141].count(-1950) == 2
    left, right = [j for j, k in enumerate(rx) if k == -1945][436:637:200]
    assert (left, right) == (438, 641) and rx[right + 1 :].index(1945) == 1
    assert rx[left : right + 1].count(1945) == 1
    nested = rx[left + 1 : right + 1]
    outer = g[1432:2141]
    assert (sum(x < 0 for x in nested), sum(x > 0 for x in nested)) == (200, 3)
    assert (sum(x < 0 for x in outer), sum(x > 0 for x in outer)) == (103, 606)
    assert counts(1945, 0, None) == (1, 6) and counts(1950, 0, None) == (2, 0)
    assert Q(2 * 709, 7) < 203
    print("Full-entry clock fails for every positive issue weight.")
    print("At weight 1/2, three pairs require a flight shortening greater than 32/63.")
    print("At weight 1, the 203-period inner interval exceeds the outer 1418/7.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
