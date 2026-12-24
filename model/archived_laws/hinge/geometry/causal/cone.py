"""Exact obstruction to any constant spacetime quadratic form on these four ranks."""

from fractions import Fraction
from math import lcm
if __package__:
    from .orders import realize
else:
    from orders import realize

PAIRS = [
    (0, 3680),
    (850, 711),
    (850, 1942),
    (2069, 1942),
    (3021, 1396),
    (3021, 2476),
    (3680, 3553),
    (3680, 2731),
    (2475, 711),
    (3807, 3934),
    (3149, 2732),
]


def coordinates(delta):
    return [x * y for i, x in enumerate(delta) for y in delta[: i + 1]]


def check():
    _, ranks = realize()
    values = []
    different = []
    for i, j in PAIRS:
        delta = [a - b for a, b in zip(ranks[j], ranks[i], strict=True)]
        assert sum(delta) > 0
        sign = 1 if min(delta) > 0 else -1
        different.append(sign)
        values.append([sign * y for y in coordinates(delta)])
    assert set(different) == {-1, 1}
    # Find the integer dependence by rational elimination. Its sign and exact
    # vanishing are checked again on all ten monomials below.
    M = [[Fraction(x) for x in row] for row in zip(*values, strict=True)]
    for k in range(10):
        j = next(i for i in range(k, 10) if M[i][k])
        M[k], M[j] = M[j], M[k]
        M[k] = [v / M[k][k] for v in M[k]]
        for h in range(10):
            if h != k:
                M[h] = [x - M[h][k] * y for x, y in zip(M[h], M[k], strict=True)]
    coeff = [-row[-1] for row in M] + [Fraction(1)]
    z = lcm(*(c.denominator for c in coeff))
    weight = [int(c * z) for c in coeff]
    assert min(weight) > 0
    assert all(
        sum(c * x for c, x in zip(weight, column, strict=True)) == 0
        for column in zip(*values, strict=True)
    )
    for pair, side, c in zip(PAIRS, different, weight, strict=True):
        print(*pair, "ordered" if side == 1 else "incomparable", c)
    print("positive dependence on all ten quadratic monomials verified")


if __name__ == "__main__":
    assert __debug__
    check()
