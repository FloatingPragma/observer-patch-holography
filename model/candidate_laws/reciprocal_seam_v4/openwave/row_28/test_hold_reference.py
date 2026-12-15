"""Independent finite checks for the two stationary reference readings."""

from fractions import Fraction as F
from itertools import combinations, permutations

import numpy as np

from ..row_26 import colour_ruler as c

HOME = "ABCDEFGHI"
VISITS = (
    ("DG",),
    ("GH",),
    ("BC", "GI"),
    ("CD", "BF"),
    ("DE", "AB"),
    ("DG",),
    ("GH",),
    ("BC", "GI"),
)


def ancestors(target, t):
    sites = {target}
    for layer in reversed(VISITS[:t]):
        for edge in layer:
            if sites.intersection(edge):
                sites.update(edge)
    return "".join(sorted(sites))


def placements(n, left):
    if not n:
        yield frozenset()
    else:
        for x in combinations(sorted(left), 3):
            triple = frozenset(x)
            for tail in placements(n - 1, left - triple):
                yield tail | {triple}


def test_commuting_reference_and_reachable_holders():
    sites = "BCDEGHI"
    for t in (7, 8):
        for home in "GD":
            assert ancestors(home, t) == sites
    for k in range(3):
        all_words = set(placements(k, set(sites)))
        assert len(all_words) == (1, 35, 70)[k]
        for a, b in zip(sites, sites[1:]):
            flip = {a: b, b: a}
            moved = {
                frozenset(frozenset(flip.get(i, i) for i in triple) for triple in word)
                for word in all_words
            }
            assert moved == all_words
        for i, j in combinations(sites, 2):
            same = aligned = polarized = 0
            for word in all_words:
                occupied = set().union(*word)
                polarized += i not in occupied
                same += any({i, j} <= x for x in word)
                aligned += {i, j}.isdisjoint(occupied)
            n = len(all_words)
            assert F(polarized, n) == F(7 - 3 * k, 7)
            assert (
                F(3 * same + (n - aligned - same), 3 * n) == (0, F(1, 3), F(11, 21))[k]
            )


def test_pair_marginal_at_the_uniform_preparation():
    d = np.zeros((3, 3, 3))
    for a, b, h in permutations(range(3)):
        d[a, b, h] = (a - b) * (b - h) * (h - a) / 2
    pair = np.einsum("ijk,abk->ijab", d, d).reshape(9, 9) / 6
    np.testing.assert_allclose(pair, c.ODD / 3)
    # The same three-outcome filter is used on both halves of the lottery.
    choices = [*c.COLOUR, *(c.ONE - c.COLOUR - c.COLOUR.conj())]
    rho = []
    g = []
    sign = []
    for j, x in enumerate(choices):
        q = c.COLOUR[j % 12]
        rho.append(
            (
                3 * pair
                + 6 * np.kron(x, x)
                + 6 * np.kron(x, c.MIXED)
                + 6 * np.kron(c.MIXED, x)
            )
            / 21
        )
        local = (4 * x + 3 * c.MIXED) / 7
        a, b = [np.trace(u @ local).real for u in (q, q.conj())]
        g.append(c.full_gain((a, b, 1 - a - b)))
        sign.append(a - b)
    np.testing.assert_allclose(np.mean(rho, axis=0), np.eye(9) / 9, atol=1e-14)
    np.testing.assert_allclose(g[:12], 4 / 7)
    np.testing.assert_allclose(np.mean(g), -1 / 14)
    np.testing.assert_allclose(np.mean(sign), 2 / 7)


def test_one_wrong_letter():
    # Real and imaginary integer amplitudes after stripping a factor 1/2 per count.
    r = np.eye(9, dtype=int)
    im = np.zeros_like(r)
    for t, layer in enumerate(VISITS, 1):
        swap = np.arange(9)
        for edge in layer:
            a, b = map(HOME.index, edge)
            swap[a], swap[b] = b, a
        r, im = r + im + r[swap] - im[swap], im - r + im[swap] + r[swap]
        if t == 7:
            saved = r * r + im * im
    last = r * r + im * im
    np.testing.assert_array_equal(last.sum(axis=0), 4**8)
    g, h, d = map(HOME.index, "GHD")
    assert (
        "".join(HOME[x] for x in np.flatnonzero(4 * saved[g] != last[g])) == "BCDEGHI"
    )
    assert F(int(saved[g, h]), 4**7) == F(5, 16)
    assert F(int(last[g, h]), 4**8) == F(1, 32)
    np.testing.assert_array_equal(4 * saved[d], last[d])
