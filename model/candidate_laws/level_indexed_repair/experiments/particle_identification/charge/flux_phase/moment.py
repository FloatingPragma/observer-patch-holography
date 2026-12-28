"""Exact checks for charge-alias bounds from flux residues and an independent second moment."""

from collections import Counter
from fractions import Fraction as F


def centered(q, modulus):
    return (q + modulus // 2) % modulus - modulus // 2


def compare(population, modulus):
    assert modulus >= 3 and modulus % 2 == 1
    assert sum(population.values()) == 1 and all(p >= 0 for p in population.values())
    weights = Counter()
    for q, p in population.items():
        weights[centered(q, modulus)] += p
    floor = sum(q * q * w for q, w in weights.items())
    second = sum(q * q * p for q, p in population.items())
    costs = sum(
        (modulus**2 - 2 * modulus * abs(q)) * (w - population.get(q, 0))
        for q, w in weights.items()
    )
    assert 0 <= costs <= second - floor
    assert (second == floor) == all(
        p == 0 or q == centered(q, modulus) for q, p in population.items()
    )
    return weights, floor, second, costs


def main():
    base = {-1: F(1, 4), 0: F(1, 2), 1: F(1, 4)}
    weights, floor, second, loss = compare(base, 3)
    assert weights == base and floor == second == F(1, 2) and loss == 0
    for r, alias, capacity in [(-1, 2, F(1, 30)), (0, -3, F(1, 90)), (1, -2, F(1, 30))]:
        rival = {**base, r: base[r] - capacity, alias: capacity}
        w, _, s, spent = compare(rival, 3)
        assert w == weights and s == F(3, 5) and spent == s - floor
    # A very rare high charge undetectable by the three-angle survey.
    rival = {**base, 0: base[0] - F(1, 90000), 300: F(1, 90000)}
    w, _, s, spent = compare(rival, 3)
    assert w == weights and spent < s - floor and s == F(3, 2)
    single = {-3: F(2, 3), 6: F(1, 3)}
    for sign, neutral in ((1, F(0)), (-1, F(5, 9))):
        double = Counter()
        for x, px in single.items():
            for y, py in single.items():
                double[x + sign * y] += px * py
        w, _, s, _ = compare(double, 3)
        assert w == {0: 1} and s == 36 and double[0] == neutral
    w, _, s, spent = compare({0: F(99, 100), 3: F(1, 100)}, 3)
    assert w == {0: 1} and s == spent == F(9, 100)
    for m in (3, 5, 7, 9):
        for q in range(-4 * m, 4 * m + 1):
            compare({q: F(1)}, m)
    print(
        "At S <= 3/5 the example permits at most 1/30 outside the roster and 1/90 false neutral."
    )
    print(
        "At S = 1/2 every populated integer charge equals its centered representative."
    )


if __name__ == "__main__":
    main()
