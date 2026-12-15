"""Check the terminal alternating score and one A visit of pair_triple.md."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb

import numpy as np

from . import mechanical_wall as wall


def sign(x, y, z):
    return (y - x) * (z - x) * (z - y) // 2


def moment(bra, ket):
    """Same-ray all-yes probability operator, averaged over fourth-root phases."""
    if sorted(bra) != sorted(ket):
        return 0
    s = len(set(bra))
    return sum(
        Fraction(weight * comb(3 - s, k - s), 20 * comb(3, k) * k ** len(bra))
        for k, weight in enumerate((3, 8, 9), 1)
        if k >= s
    )


def test_common_ray_decoder():
    # The phase filter kills every nonzero multiplicity mismatch, at most three.
    assert all(sum((1j) ** (n * j) for j in range(4)) == 0 for n in range(1, 4))
    triples = tuple(product(range(3), repeat=3))
    for u, v in product(triples, repeat=2):
        pairs = sum(
            moment(u[:i] + u[i + 1 :], v[:i] + v[i + 1 :])
            for i in range(3)
            if u[i] == v[i]
        )
        score = int(u == v) + 10 * moment(u, v) - 4 * pairs
        assert score == Fraction(sign(*u) * sign(*v), 6)


def swap(w, j):
    return w[:j] + (w[j + 1], w[j]) + w[j + 2 :]


def after(w):
    """Compute 24 times each weight with Gaussian integer amplitudes."""
    terms = (
        (w, 1, 0),
        (swap(w, 1), 0, 1),
        (swap(w, 3), 0, 1),
        (swap(swap(w, 1), 3), -1, 0),
    )
    for j in range(4):
        paths = defaultdict(lambda: [0, 0])
        for q, x, y in terms:
            s = sign(*q[j : j + 3])
            a = paths[q[:j] + q[j + 3 :]]
            a[0] += s * x
            a[1] += s * y
        yield sum(x * x + y * y for x, y in paths.values())


def test_all_products():
    table = {}
    for w in product(range(1, 4), repeat=6):
        before = tuple(4 * sign(*w[j : j + 3]) ** 2 for j in range(4))
        table[w] = before, tuple(after(w))
    assert table[(1, 2, 1, 1, 3, 1)] == ((0, 0, 0, 0), (0, 2, 2, 0))
    assert table[(1, 2, 3, 1, 1, 1)] == ((4, 4, 0, 0), (4, 4, 0, 0))
    assert Counter(sum(b) - sum(a) for a, b in table.values()) == {
        0: 621,
        4: 54,
        -4: 54,
    }
    assert all(sum(a) == sum(b) == 0 for w, (a, b) in table.items() if len(set(w)) < 3)

    # Independently propagate all products with the six-holder simulator.
    z = wall.turn(np.eye(729), wall.A).reshape((3,) * 6 + (729,))
    alt = np.array([sign(*t) for t in product(range(3), repeat=3)])
    for j in range(4):
        y = np.moveaxis(z, (j, j + 1, j + 2), (0, 1, 2)).reshape(27, 27, 729)
        amps = np.einsum("i,ijk->jk", alt, y)
        np.testing.assert_array_equal(
            4 * (abs(amps.real) ** 2 + abs(amps.imag) ** 2).sum(axis=0),
            [b[j] for _, b in table.values()],
        )
