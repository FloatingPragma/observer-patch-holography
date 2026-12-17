"""Independent checks on six colours and a complete sweep of two runs."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import sqrt

import numpy as np

from . import lasting_group as g


def test_receipt_and_turn():
    saved = json.loads(g.OUT.read_bytes())
    assert g.report() == saved
    assert saved["spacer_probability_above"] == "13/200"
    assert saved["separable_spacer_wrong_sum_above"] == "13/300"
    jump = max(
        abs(a * a - b * b) for a, b in combinations(range(-6, 7), 2) if b - a in (1, 4)
    )
    assert jump == 32
    u = F("0.7854") ** 2 + F(jump, 216) ** 2
    sinc = 1 - u / 6 + u**2 / 120 - u**3 / 5040
    assert (F("0.78539") * sinc) ** 2 > 1 - F(71, 100) ** 2
    assert F(354, 1000) ** 2 > F(1, 8)


def test_binary_sweeps():
    # Directly enumerate all crossing routes on 16 places including both walls.
    _, phases = g.route()
    packed = [(7 << i) | (7 << j) for i in range(11) for j in range(i + 3, 14)]
    for order in (phases[-15:], [i % 7 for i in range(15)]):
        for phase in range(7):
            edges = sorted(range(15), key=lambda x: (order[x] - phase) % 7)
            a = np.zeros((len(packed), len(packed)))
            for col, w in enumerate(packed):
                routes = {w: 1.0}
                for k in edges:
                    more = {}
                    for x, r in routes.items():
                        if (x >> k ^ x >> (k + 1)) & 1:
                            y = x ^ (3 << k)
                            assert y not in routes
                            routes[x] = r * 0.71
                            more[y] = r / sqrt(2)
                    routes.update(more)
                a[:, col] = [routes.get(q, 0) for q in packed]
            assert np.linalg.norm(a, 2) < 0.87


def test_local_sum_factor_and_controls():
    # Use arbitrary colour words, including the copied-label control.
    words = list(product(range(3), repeat=6))

    def shifted(w):
        return tuple((a + 1) % 3 for a in w)

    for cut in (1, 2, 4, 5):

        def decode(w):
            return (
                sum(w[:cut]) % 3,
                -sum(w[cut:]) % 3,
                tuple((a - w[0]) % 3 for a in w[1:cut]),
                tuple((a - w[cut]) % 3 for a in w[cut + 1 :]),
            )

        assert len(set(map(decode, words))) == len(words)
        for w in words:
            a, b, *aux = decode(w)
            assert (a == b) == (sum(w) % 3 == 0)
            assert list(decode(shifted(w))) == [(a + cut) % 3, (b + cut) % 3, *aux]

    # Every determinant division lies in both +1 subspaces, even a true split.
    def sign(triple):
        x, y, z = triple
        return (y - x) * (z - x) * (z - y) // 2

    for left in combinations(range(6), 3):
        right = sorted(set(range(6)) - set(left))
        for p, q in product(permutations(range(3)), repeat=2):
            d = dict(zip((*left, *right), p + q, strict=True))
            w = shifted([d[k] for k in range(6)])
            assert sum(w) % 3 == 0
            assert sign(w[i] for i in left) * sign(w[i] for i in right) == sign(
                p
            ) * sign(q)
    # A copied product label has independent uniform Fourier answers.
    assert Counter(sum(w) % 3 for w in words) == {0: 243, 1: 243, 2: 243}


def test_two_logical_checks():
    # Sum of wrong projectors dominates I - |Bell><Bell| on the decoded axes.
    shift = np.roll(np.eye(3), 1, axis=0)
    joint = np.kron(shift, shift)
    bell = np.eye(3).ravel() / sqrt(3)
    good = np.diag(np.eye(3).ravel())
    agree = (np.eye(9) + joint + joint.T) / 3
    np.testing.assert_allclose(good @ agree, np.outer(bell, bell), atol=1e-15, rtol=0)
    assert (
        np.linalg.eigvalsh(np.eye(9) - good - agree + np.outer(bell, bell))[0] > -1e-14
    )
    assert abs(1 - agree[0, 0] - 2 / 3) < 1e-15
