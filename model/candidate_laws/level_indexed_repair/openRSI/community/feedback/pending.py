"""Exact price comparisons over independent tables and adaptive two-index policies."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product

SIGNS = (-1, 1)
WORDS = tuple(product(SIGNS, repeat=2))
TABLES = tuple(product(SIGNS, repeat=4))
FAIR = (0, 0, 0, 0)


def pending(price):
    return 2 * sum(map(price, TABLES)) / len(TABLES) - price(FAIR)


def query(j, xi, z):
    return (0,) * (2 * j) + (z, xi * z) + (0,) * (2 * (1 - j))


def control():
    c = F(3, 4)

    def f(x, y):
        return (x[0] + c * y[0]) ** 2 / (1 + c * x[0] * y[0])

    def gap(x):
        return pending(lambda y: f(x, y)) - sum(f(x, query(0, 1, z)) for z in SIGNS) / 2

    assert pending(gap) == -(c**2)
    # Both flags first, then the second question, then the first.
    # The atoms give failure and each successful reply, respectively.
    atoms = ((FAIR, F(1, 2)),) + tuple((query(0, 1, z), F(1, 4)) for z in SIGNS)
    initial = sum(f(x, y) for x in TABLES for y in TABLES) / 256
    final = sum(p * q * f(x, y) for x, p in atoms for y, q in atoms)
    assert initial == 1 and final == F(1, 2) + c**2 / 4
    first_gap = (pending(gap) + gap(FAIR)) / 4
    second_gap = (
        sum(
            q
            * (
                pending(lambda x: f(x, y))
                - sum(f(query(0, 1, z), y) for z in SIGNS) / 2
            )
            for y, q in atoms
        )
        / 2
    )
    assert first_gap + second_gap == initial - final
    print("Both pending", pending(gap), "total gap", initial - final)


def positive():
    def price(x, y, z):
        score = 2 * x[0] + 3 * x[1] * y[2] - y[0] * z[1] + x[3] * y[1] * z[2]
        return F(score**2, (3 + x[1]) * (4 - y[2]) * (3 + z[3]))

    @lru_cache(None)
    def value(state):
        choices = []
        for i, slot in enumerate(state):
            if len(slot) == 4:
                continue

            def step(new):
                return value(state[:i] + (new,) + state[i + 1 :])

            if not slot:
                choices.extend((step(FAIR) + step(word)) / 2 for word in WORDS)
            else:
                for j, xi in enumerate(slot):
                    choices.append(sum(step(query(j, xi, z)) for z in SIGNS) / 2)
        return max(choices) if choices else price(*state)

    optimum = value(((), (), ()))
    bound = sum(price(*row) for row in product(TABLES, repeat=3)) / len(TABLES) ** 3
    assert optimum <= bound
    print("Adaptive maximum", optimum, "uniform tables", bound)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    control()
    positive()
