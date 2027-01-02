"""What a passive copy of the sector dial would have to do. See RETURN_SECTORS.md."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
# Ordered by (receipt number modulo 3, bit of mark increase).
SAMPLES = ((21, 3, 4, 22, 2, 71), (3, 24, 4, 43, 2, 5))
N = 104
R = (150, 147, 147, 144, 144, 144, 144)


def panel(seven, head, *trials):
    assert head[1:] == [0, 0, 0, 113, 118]
    for side, site in enumerate((19, 40)):
        books, series = [], []
        for r, trial in zip(R, trials, strict=True):
            (grants, start, *laps), _ = trial
            assert tuple(grants) in seven["allocations"]()
            assert seven["allocations"]()[tuple(grants)] == r
            assert start == [121, 122] and len(laps) == N
            n = (198, r)[side]
            assert n % 3 == 0
            books.append(tuple(seven["event"](w, site) for w, _ in laps))
            raw = [marks[side] for _, marks in laps]
            series.append(raw)
            for book, marks in zip(books[-1], raw, strict=True):
                assert len(marks) == n == sum((t & 7) >= 3 for t in book)
                assert (
                    tuple((start[side] + j) % 3 for j in (n, 2 * n))
                    == (start[side] % 3,) * 2
                )
                labels = [
                    (i % 3, int(marks[i - 1] > marks[i - 2])) for i in SAMPLES[side]
                ]
                assert labels == list(product(range(3), range(2)))

        # At the chosen station a single erased mark per purchase hides a
        # change of answer. At its peer even the unredacted streams agree.
        for changed, target, i in ((6, 19, 9), (7, 40, 7)):
            assert books[3] == books[changed - 1]
            for a, b in zip(series[3], series[changed - 1], strict=True):
                if target != site:
                    assert a == b
                    continue
                assert a[: i - 1] == b[: i - 1] and a[i:] == b[i:]
                x = a[i - 2]
                assert a[i - 2 : i + 1] == [x, x, x + 3]
                assert b[i - 2 : i + 1] == [x, x + 3, x + 3]
    print("Reversed", head[0], "six labels at both ends on all 7 x 104 purchases.")


def thresholds():
    # (P19,4 / P19,1)/(P40,4 / P40,1) squared in the square-root proposal.
    c = F(198, R[3]) / F(198, R[0])
    assert c == F(25, 24) and isqrt(c.denominator) ** 2 != c.denominator
    a, b, d = 198 // 3, R[0] // 3, R[3] // 3
    assert (a, b, d) == (66, 50, 48)
    for k, tol, needed in ((1, 0, 1), (103, 0, 102), (103, F(1, 1000), 97)):
        assert needed < (a - d) * k
        cap2 = c * (1 + tol) ** 2
        assert F(b * k, d * k + needed - 1) ** 2 > cap2
        assert F(b * k, d * k + needed) ** 2 <= cap2
        print("Intervals", k, "relative allowance", tol, "extra turns at least", needed)
    assert (3 * N, 6 * N) == (312, 624)
    e = F(1, 10**6)
    r_upper = F(1001, 10**6)
    assert e / (1 - 3 * e) < r_upper**2
    trace = F(6, 1000) + 6 * r_upper + 4 * e / (1 - e)
    assert trace < F(13, 1000) < F(3, 1000) * 5
    assert F(4, 1000) < 1 - trace
    s = F(2, 3) - F(3, 1000)
    bound = 198 * 150 * s**2 / (F(265, 2) * F(193, 2))
    assert bound > F(1023, 1000)
    assert F(1023, 1000) ** 2 > c * F(1001, 1000) ** 2
    print("Noisy three-level control gives Z at least", bound)


def check(folder=HERE):
    seven = run_path(str(folder / "seven.py"))
    rows = seven["S"]["T"]["READ"](folder / "seven.json.gz", seven["DIGEST"])
    assert [row[0][0] for row in rows] == [False, True]
    for row in rows:
        panel(seven, *row)
    thresholds()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    check()
