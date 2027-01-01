"""Decompose the apparent four-coast reading at W by payer on the original books."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
JOINT = HERE.parents[1] / "particle_identification/joint"
C = run_path(str(JOINT / "coast_masses/read.py"))
W, S = C["W"], C["S"]
PAYERS = (2038, S, 1940)
WINDOWS = (("11/2", 1), ("10/2", 2), ("11/0", 1), ("10/2", 1))


def count(data, setting, hand, i):
    row = data["cases"][f"divider/{setting}/{hand}"]
    journals = C["decode"](row, data["doors"])
    a, b = C["prompt_echoes"](journals)[i:i + 2]

    def by_payer(start, end):
        result = tuple(sum(inc and v == u and start < t <= end
                           for inc, v, t in journals[W]) for u in PAYERS)
        assert sum(result) == end - start
        return result

    return tuple(by_payer(x, y) for x, y in zip(a, b))


def slopes(rows, prices):
    def elapsed(row):
        return sum(n * p for n, p in zip(row, prices, strict=True))

    for outgoing, incoming in rows:
        s, r = elapsed(outgoing), elapsed(incoming)
        assert min(s, r) > 0
        yield Q(r - s, r + s)


def check():
    data = C["load"](JOINT / "frequency/books.json.gz")
    for hand in range(3):
        rows = [count(data, k, hand, i) for k, i in WINDOWS]
        assert rows == [
            ((3, 1, 1), (3, 1, 2)), ((2, 1, 1), (1, 1, 1)),
            ((3, 1, 2), (3, 1, 1)), ((1, 1, 1), (1, 1, 2)),
        ]
    assert list(slopes(rows, (1, 1, 1))) == [Q(1, 11), -Q(1, 7), -Q(1, 11), Q(1, 7)]
    for p, q, r in product(range(5), repeat=3):
        if p + q + r == 0:
            continue
        a, b, c, d = slopes(rows, (p, q, r))
        assert a == -c and (b == -d) == (p == r)
        if p == r and p:
            s = Q(q, p)
            for h in (1, Q(11, 10), 2):
                inferred = (b / a)**2 * (h*h - a*a) / (h*h - b*b)
                assert inferred == ((h*(9+2*s))**2 - 1) / ((h*(5+2*s))**2 - 1)
                if h == s == 1:
                    assert inferred == Q(5, 2)
    print("All four fixed-link windows at three starting hands. The emitter adds no excess.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
