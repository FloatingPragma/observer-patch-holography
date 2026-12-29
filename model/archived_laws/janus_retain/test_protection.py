"""An instrument constraint on four weak slots, with all weights exact.

This is an algebraic extension. The measured Janus block only tests signs.
"""

from itertools import product
from math import prod

from .law import G
from ..janus_balance.exact import Q

WORDS = tuple(product((1, -1), repeat=4))
EVEN = tuple(x for x in WORDS if prod(x) == 1)
ODD = tuple(y for y in WORDS if prod(y) == -1)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def opposite(x):
    return tuple(-a for a in x)


def conditional(x, y):
    if prod(x) == prod(y):
        return Q()
    return (1 + G * dot(x, y)) / 8


def test_response_bound_and_marginals():
    for y in WORDS:
        # Average absolute overlap on even inputs, divided by four.
        bound = sum(abs(dot(x, y)) for x in EVEN)
        assert bound == (16 if y in ODD else 8)
    for x in WORDS:
        assert sum(conditional(x, y) for y in WORDS) == 1
        for i in range(4):
            assert sum(y[i] * conditional(x, y) for y in WORDS) == G * x[i]
        for y in WORDS:
            assert conditional(x, y) >= 0
            assert conditional(x, y) + conditional(opposite(x), y) == (
                Q() if prod(x) == prod(y) else Q(1) / 4
            )


def scale(y, x):
    assert x in EVEN and y in ODD
    return dot(x, y) // 2


def test_isometry_and_recovery():
    # Factor out "a" and its square root normalization on both sides.
    a2 = (1 + G) / 2
    ratio = G / a2
    assert a2 * (1 + ratio * ratio) == 1
    for y in ODD:
        for x in EVEN:
            d = scale(y, x)
            assert d * d == 1
            assert a2 * (1 + ratio * d) * (1 + ratio * d) / 8 == conditional(x, y)
        for word in EVEN[:4]:
            # Unnormalized plus vector of each complement pair.
            state = {x: int(x == word or x == opposite(word)) for x in EVEN}
            marked = {x: (1 + ratio * scale(y, x)) * state[x] for x in EVEN}
            restored = {
                x: a2 * (marked[x] - ratio * scale(y, x) * marked[opposite(x)])
                for x in EVEN
            }
            assert restored == state
            assert sum(a2 * u * u / 8 for u in marked.values()) == Q(2) / 8


def test_phase_witness():
    def swap(x):
        a, b, c, d = x
        return a, -b, -c, d

    def mean(vector):
        return sum(vector[x] * vector[swap(x)] for x in EVEN)

    for sign in (-1, 1):
        p = (1, 1, -1, -1)
        v = {
            x: Q(
                int(x in (p, opposite(p)))
                + sign * int(x in (swap(p), opposite(swap(p))))
            )
            / 2
            for x in EVEN
        }
        assert sum(z * z for z in v.values()) == 1
        randomized = {x: v[x] * x[0] * x[1] for x in EVEN}
        assert mean(v) == sign and mean(randomized) == -sign
        for y in ODD:
            for vector in (v, randomized):
                assert (
                    sum(conditional(x, y) * z * z for x, z in vector.items())
                    == Q(1) / 8
                )
