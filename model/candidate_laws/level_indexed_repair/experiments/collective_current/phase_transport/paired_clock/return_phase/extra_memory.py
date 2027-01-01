"""Clock witnesses with additional quantum memory. See BOUND.md."""

from fractions import Fraction
from itertools import accumulate, combinations, permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
P = run_path(str(HERE.parent / "period_bounds/check.py"))
PATTERNS = sorted(set(permutations((1, 1, 2))))


def local():
    total = 0
    for held in (False, True):
        for key, mask, (a, _, _) in R["books"](held):
            if key[0] != 202 or mask not in R["MASKS"]:
                continue
            word = a.payers[:27]
            assert len(word) == 27 and word[12:] == word[:-12]

            # Equal *formal* lags count a,b,c separately. Distinct formal lags
            # may coincide on some clock, preserving every equality used here.
            def lag(i, j):
                return tuple(len(range(i + ((k - i) % 3), j, 3)) for k in range(3))

            witnesses = {
                lag(i, j) for i, j in combinations(range(27), 2) if word[i] != word[j]
            }
            required = {
                lag(i, j) for i, j in combinations(range(27), 2) if (j - i) % 12
            }
            assert witnesses == required and len(witnesses) == 57
            for pattern in PATTERNS:
                dates = list(accumulate(pattern * 9, initial=0))[:27]
                assert len({t % 16 for t in dates}) == 12
                assert all(
                    (dates[i] - dates[j]) % 16 or word[i] == word[j]
                    for i, j in combinations(range(27), 2)
                )
                lags = {
                    dates[j] - dates[i]
                    for i, j in combinations(range(27), 2)
                    if word[i] != word[j]
                }
                assert set(range(1, 16)) <= lags
            total += 1
    assert total == 24 and Fraction(sum(range(16)), 16) == Fraction(15, 2)
    return total


def shared():
    a, b, c = (P[k] for k in "ABC")

    def label(q, x):
        return (0 if x in (a, b, c) else q, x)

    panels = {
        d[-1]: P["comparisons"](books, marks)
        for d, books, marks in P["PATTERN"]["LAB"]["records"](True)
        if d[:4] == (202, 1, True, 4) and d[-1] in P["MASKS"]
    }
    assert set(panels) == set(P["MASKS"])
    edges = {
        (label(q, x), i, label(q, y), j)
        for q, rows in panels.items()
        for x, i, y, j in rows
    }
    periods = dict.fromkeys({x for x, _, _, _ in edges}, 12000)
    assert len(periods) == 3 + 4 * 82
    total = 0
    for shape in PATTERNS:
        gaps = tuple(750 * i for i in shape) * 4
        for other in (gaps, (1000,) * 12):
            P["witness"](
                edges, periods, True, {(0, a): gaps, (0, b): other, (0, c): other}
            )
            total += 1
    assert total == 6
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("A books with all 15 lag distinctions in every permutation", local())
    print("Joint assignments across all four preparations", shared())
