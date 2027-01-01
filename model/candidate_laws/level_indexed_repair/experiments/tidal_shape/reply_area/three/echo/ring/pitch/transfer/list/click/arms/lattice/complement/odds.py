"""Infer two spatial odds ratios from two shorter ones on the last-payment books."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

N = run_path(str(Path(__file__).resolve().with_name("neighborhood.py")))
F = N["F"]


def table(rows, i, j):
    counts = Counter((x[i], x[j]) for x in rows)
    return tuple(counts[k] for k in product((0, 1), repeat=2))


def odds(counts):
    a, b, c, d = counts
    assert min(counts) > 0
    return Fraction(a * d, b * c)


def read_scale(counts):
    inverse = 1 / (odds(counts) - 1)
    root = isqrt(inverse.numerator)
    assert root > 0 and root * root == inverse
    return root


def predict(first, second):
    # Cayley-Hamilton with determinant normalized to one.
    steps = [0, read_scale(first), read_scale(second)]
    trace = Fraction(steps[2], steps[1])
    for _ in range(2):
        steps.append(trace * steps[-1] - steps[-2])
    assert steps == [0, 1, 3, 8, 21]
    return tuple(1 + Fraction(1, x * x) for x in steps[1:])


def check_path(rows, expected):
    for i, j in combinations(range(len(rows[0])), 2):
        assert odds(table(rows, i, j)) == expected[j - i - 1]


def main():
    # panel() verifies both paces and both priorities against the 320 lists.
    rows = N["panel"]()
    assert len(rows) == 320 and "OOOOOO" in rows
    flip = str.maketrans("LR", "RL")
    assert sorted(s[::-1].translate(flip) for s in rows) == rows
    chain = [F["bits"](s)[1:] for s in rows if s[0] == "O"]
    expected = predict(table(chain, 0, 1), table(chain, 0, 2))
    assert expected == (2, Fraction(10, 9), Fraction(65, 64), Fraction(442, 441))
    t = F["T"]
    assert t == ((2, 1), (1, 1))
    for anchor, step in product(range(6), (1, -1)):
        ordered = [
            tuple(
                int(s[(anchor + k * step) % 6] == ("R" if step == 1 else "L"))
                for k in range(1, 6)
            )
            for s in rows
            if s[anchor] == "O"
        ]
        assert len(ordered) == 144
        assert Counter(ordered) == {
            x: t[0][x[0]] * prod(t[a][b] for a, b in zip(x, x[1:]))
            for x in product((0, 1), repeat=5)
        }
        check_path(ordered, expected)
        for bit, size in ((0, 89), (1, 55)):
            boundary = [x[:-1] for x in ordered if x[-1] == bit]
            assert len(boundary) == size
            check_path(boundary, expected)
            symmetric = Counter(boundary) == Counter(x[::-1] for x in boundary)
            assert symmetric == (bit == 0)
            if symmetric:
                assert [sum(x[i] for x in boundary) for i in range(4)] == [
                    21,
                    24,
                    24,
                    21,
                ]
        assert sum(x[0] for x in ordered) == 34 and sum(x[-1] for x in ordered) == 55
    control = table([F["bits"](s) for s in rows], 1, 4)
    assert control == (168, 64, 64, 24) and odds(control) == Fraction(63, 64)
    observed = [table(chain, 0, j) for j in range(1, 5)]
    for d, counts in enumerate(observed, 1):
        print(d, counts, odds(counts))
    print("No outside condition", control, odds(control))
    return observed, control


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
