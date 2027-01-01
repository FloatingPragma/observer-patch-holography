"""Compare the installed hand with the slot dates on the same receipt words."""

from collections import Counter
from fractions import Fraction as Q
from itertools import chain, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE.parent / "vary.py"))
D, UNIT = V["D"], V["U"]
THIRD = Q(1, 3)


def error(rate, gaps):
    def circular(x):
        return abs(x - round(x))

    return max(circular(rate * gap - THIRD) for gap in gaps)


def optimum(gaps):
    """Enumerate intersections of the linear errors at 29, using integer gaps."""
    # The period is one. For each choice of winding, the maximum of the
    # absolute errors is convex and minimized where two slopes oppose.
    candidates = {Q(0), Q(1)}
    for a in gaps:
        for b in gaps:
            for n in range(a + b + 1):
                candidates.add((n + 2 * THIRD) / (a + b))
    return min((error(r, gaps), r) for r in candidates)


def read():
    counts = {7: Counter(), 29: Counter()}
    cases = 0
    for roster, _, row in chain(D["B"]["panel"](), V["followers"]()):
        cases += 1
        for u, doors in ((7, [0, 16, 18]), (29, [14, 16, 48])):
            assert roster[str(u)][1] == doors
            word = bytes.fromhex(row["words"][str(u)])
            # Take 72 intakes on each existing calendar.
            dates = [
                (i, t)
                for i, t in D["chart"](u, word)
                if word[i] >= 3 and (u == 29 or t < 71 * D["PERIOD"])
            ]
            assert [i for i, _ in dates] == [
                i for i in range(dates[0][0], dates[-1][0] + 1) if word[i] >= 3
            ]
            assert sum(word[i - 1] < 3 for i, _ in dates) == 72
            gaps = Counter()
            for (i, t), (j, v) in pairwise(dates):
                gap, rem = divmod(v - t, UNIT)
                assert not rem
                if u == 7:
                    # Only the receipt from 16 moves with d.
                    assert (word[i], word[j], gap) in {(3, 4, 1), (4, 5, 1), (5, 3, 10)}
                gaps[gap] += 1
            if u == 7:
                assert gaps == {1: 144, 10: 71}
            else:
                assert set(gaps) == {1, 10, 11, 12}
            counts[u].update(gaps)
    assert cases == 70
    return counts


def check():
    counts = read()
    assert counts[7] == {1: 10080, 10: 4970}
    assert counts[29] == {1: 7288, 10: 2814, 11: 1528, 12: 628}
    assert optimum(counts[29]) == (Q(8, 39), Q(5, 39))
    assert UNIT == 1536
    for d, r, bound in (
        (Q(0), THIRD, Q(0)),
        (Q(3, 5), Q(5, 6), Q(0)),
        (1 - Q(1, UNIT), Q(3071, 6), Q(1, 6 * UNIT)),
    ):
        assert error(r, (1 + d, 1 - d, 10)) == bound
    # Unwrapped residuals in credits at the best rates for d=0.
    for u, rate, delta in ((7, Q(2, 11), Q(9, 11)), (29, Q(2, 13), Q(11, 13))):
        assert max(abs(rate * g - 1) for g in counts[u]) == delta
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
