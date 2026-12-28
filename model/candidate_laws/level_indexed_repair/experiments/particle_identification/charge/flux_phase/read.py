"""Check the native route coefficients, the pair ambiguities and the single-beam lookup."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


def combine(left, right, sign):
    law = Counter()
    for (q, p), (r, w) in product(left.items(), right.items()):
        law[q + sign * r] += p * w
    return law


def shift(law, offset):
    return {q + offset: p for q, p in law.items()}


def response_pi_six(law):
    # For the two zero-residue preparations all exponents are multiples of π/2.
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    assert all(q % 3 == 0 for q in law)
    return tuple(
        sum(p * roots[(q // 3) % 4][arm] for q, p in law.items()) for arm in (0, 1)
    )


def check_fourier(bound):
    size = 2 * bound + 1
    for a, b in product(range(-bound, bound + 1), repeat=2):
        # Exact kernel of the inverse: the nonconstant full root cycles sum to zero.
        powers = Counter((j * (a - b)) % size for j in range(size))
        repeat = gcd(a - b, size)
        assert powers == {k: repeat for k in range(0, size, repeat)}
        assert (len(powers) == 1) == (a == b)


def main():
    loop = Path(__file__).resolve().parent.parent / "loop/routes.py"
    records = run_path(str(loop))["validate"]()
    assert records["pairCounts"] == {
        "equal": 18,
        "distinct": 36,
        "joint": 54,
        "LR": 54,
        "RL": 54,
    }
    grid = {tuple(row["singles"]) for row in records["sourceGrid"]}
    assert grid == set(product(range(3), repeat=2))

    x = {-3: F(2, 3), 6: F(1, 3)}
    a, b = combine(x, x, 1), combine(x, x, -1)
    assert a[0] == 0 and b[0] == F(5, 9)
    for source in range(-1, 2):
        for base in (a, b):
            law = shift(base, source)
            assert all((q - source) % 3 == 0 for q in law)
            assert sum(q * p for q, p in law.items()) == source
    for left, right in grid:
        d, e = ((n + 1) % 3 - 1 for n in (left, right))
        assert combine(shift(a, d), shift(a, e), -1) == combine(
            shift(b, d), shift(b, e), -1
        )
    assert response_pi_six(a) == (F(-1, 3), F(4, 9))
    assert response_pi_six(b) == (F(5, 9), 0)
    assert [(1 + response_pi_six(law)[0]) / 2 for law in (a, b)] == [F(1, 3), F(7, 9)]

    # One complex setting for charges -1,0,+1. Imag is stored in units of √3.
    for minus, zero, plus in [
        (F(1, 5), F(3, 10), F(1, 2)),
        (0, F(1), 0),
        (F(1), 0, 0),
        (0, 0, F(1)),
    ]:
        real = zero - (minus + plus) * F(1, 2)
        imag = (plus - minus) * F(1, 2)
        assert ((1 - real) / 3 - imag, (1 + 2 * real) / 3, (1 - real) / 3 + imag) == (
            minus,
            zero,
            plus,
        )
    for bound in (1, 2, 3, 13):
        check_fourier(bound)
    print(
        "Native two-input loop: 54 joint and 108 serial pairs; all nine source choices verified."
    )
    print(
        "All nine difference laws agree for every flux; neutral-source neutral fractions are 0 and 5/9."
    )
    print(
        "Held single-traveller bright fractions at π/6: 1/3 and 7/9 for ideal visibility."
    )


if __name__ == "__main__":
    main()
