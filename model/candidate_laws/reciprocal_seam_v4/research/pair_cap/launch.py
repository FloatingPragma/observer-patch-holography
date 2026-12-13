"""Compare all visits of length at most seven on seats 0 through 4."""

from itertools import combinations
from math import lcm

from sympy.polys.domains import QQ

from .certificate import factors, adjoint


WORDS = list(combinations(range(5), 2))
CHOICE = (1, 2, 2, 2, 1, 0, 3)


def permutations():
    for i in range(4):
        swap = {i: i + 1, i + 1: i}
        yield [
            WORDS.index(tuple(sorted(swap.get(x, x) for x in pair))) for pair in WORDS
        ]


def visit(v, perm):
    # Gaussian integers with a common implicit denominator doubled at each step.
    return tuple(
        (r + s + x - y, s - r + x + y)
        for (r, s), (x, y) in zip(v, (v[i] for i in perm))
    )


def comparison(tail):
    u, h = factors(WORDS, tail)
    data = (u * h * adjoint(u)).to_list()
    den = lcm(*(int(j.denominator) for row in data for z in row for j in (z.x, z.y)))
    coeffs = [
        (i, j, int(den * z.x), int(den * z.y))
        for i, row in enumerate(data)
        for j, z in enumerate(row)
        if z
    ]

    def measure(v):
        norm = sum(x * x + y * y for x, y in v)
        value = 0
        for i, j, a, b in coeffs:
            x, y = v[i]
            r, s = v[j]
            value += x * (a * r - b * s) + y * (a * s + b * r)
        return QQ(value, norm * den)

    return measure


def majority(p, e):
    """Does the uniform range-eight lower bound strictly exceed one half?"""
    a, b = p - e, e * (1 - p) / p
    return a > b and a + b > QQ(1, 2) and (a + b - QQ(1, 2)) ** 2 > 4 * a * b


def survey():
    ops = list(permutations())
    p, e = comparison(0), comparison(4)
    states = {((1, 0),) + ((0, 0),) * 9: ()}
    for depth in range(8):
        winners = {}
        for v, path in states.items():
            weight = p(v)
            if weight > QQ(1, 2) and majority(weight, e(v)):
                winners[path] = weight
        yield depth, len(states), winners
        if depth < 7:
            states = {
                visit(v, op): path + (j,)
                for v, path in states.items()
                for j, op in enumerate(ops)
            }


if __name__ == "__main__":
    for depth, total, winners in survey():
        print(depth, total, winners)
