"""Exact Bellman recursion over all next calls on two copies with two indices."""

from fractions import Fraction
from functools import lru_cache
from itertools import product


SIGNS = (-1, 1)
WORDS = tuple(product(SIGNS, repeat=2))
UNOPENED = ()
FAILURE = (0,)


def mean_vector(code):
    vector = [1, 0, 0, 0, 0]
    if code != FAILURE:
        j, xi, z = code
        vector[1 + 2 * j] = z
        vector[2 + 2 * j] = xi * z
    return vector


def bellman(price):
    @lru_cache(None)
    def value(state):
        terms = []
        for h, code in enumerate(state):
            if len(code) in (1, 3):
                continue

            def follow(new):
                return value(state[:h] + (new,) + state[h + 1 :])

            if code == UNOPENED:
                for y in WORDS:
                    terms.append((follow(FAILURE) + follow(y)) / 2)
            else:
                for j in (0, 1):
                    terms.append(sum(follow((j, code[j], z)) for z in SIGNS) / 2)
        if terms:
            return max(terms)
        return Fraction(price(*map(mean_vector, state)))

    return value((UNOPENED, UNOPENED))


def main():
    # A linear score couples the two polynomial slots via this matrix.
    for trial in range(3):

        def coeff(i, j):
            if trial == 0:
                return int(i in (1, 2) and j in (1, 2))
            if trial == 1:
                return int(i == j and i > 0)
            return ((7 * i + 13 * j + 5 * i * j) % 11) - 5

        def price(left, right):
            return (
                sum(
                    coeff(i, j) * a * b
                    for i, a in enumerate(left)
                    for j, b in enumerate(right)
                )
                ** 2
            )

        bound = sum(coeff(i, j) ** 2 for i in range(5) for j in range(5))
        tables = tuple((1,) + v for v in product(SIGNS, repeat=4))
        assert sum(price(x, y) for x in tables for y in tables) == 256 * bound
        optimum = bellman(price)
        print("Trial", trial, "maximum", optimum, "prior", bound)
        assert optimum <= bound
        if trial == 0:
            assert optimum == bound
        if trial == 1:
            assert optimum < bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
