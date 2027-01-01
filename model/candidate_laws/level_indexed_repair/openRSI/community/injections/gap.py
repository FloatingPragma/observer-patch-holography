"""Certify the exchange bound at n=3, s=1/2, for both allowed lengths."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb


def inner(g, w):
    d = sum(i != j for i, j in zip(g, w, strict=True))
    return F(1, 2**d)


def check(k):
    symbols = range(3)
    labels = list(permutations(symbols, k))
    gram = [[inner(g, h) for h in labels] for g in labels]
    # G <= 4 I by the row sums. G >= 2^(-k) I from the full word basis.
    assert len(gram) == 6 and max(map(sum, gram)) <= 4
    r = 1 - F(1, 2 ** (k + 2))

    # Expand G^(-1/2) e_0 = sum_j binom(2j,j) (I-G/4)^j e_0 / (2*4^j).
    # Use integer powers of 2^(k+2) (I-G/4) and a common denominator.
    base = 2 ** (k + 2)
    assert all((base * v / 4).denominator == 1 for row in gram for v in row)
    matrix = [
        [int(base * (int(i == j) - v / 4)) for j, v in enumerate(row)]
        for i, row in enumerate(gram)
    ]
    length = 1024
    denominator = 2 * (4 * base) ** (length - 1)
    total = [0] * 6
    power = [1] + [0] * 5
    for j in range(length):
        factor = comb(2 * j, j) * (4 * base) ** (length - 1 - j)
        total = [a + factor * v for a, v in zip(total, power, strict=True)]
        power = [sum(a * b for a, b in zip(row, power, strict=True)) for row in matrix]

    # The overlap vector of a unit word has six entries bounded by one.
    tail = 3 * r**length / (2 * (1 - r))
    grid = 10**10
    assert tail < F(1, grid)
    approx = {}
    for w in product(symbols, repeat=k):
        numerator = sum(v * inner(g, w) for v, g in zip(total, labels, strict=True))
        approx[w] = F((grid * numerator) // denominator, grid)
    # Truncation and grid rounding each cost <= 1/grid per overlap.
    # Each true entry is at most 1. Two products cost <= 9/grid.
    best = F(0)
    width = 1 if k == 2 else 2
    for g, word in product(labels, approx):
        h = word[:width] + g[width:]
        other = g[:width] + word[width:]
        if h in labels:
            value = abs(approx[g] * approx[word] - approx[h] * approx[other])
            best = max(best, value)
    lower = best - F(9, grid)
    assert lower > 0
    bound = lower**2 / (8 * 2**k)
    target = F(6, 100000) if k == 2 else F(8, 1000000)
    assert bound > target
    print(f"k={k} certified gap above {target}, exchange magnitude at least {lower}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for size in (2, 3):
        check(size)
