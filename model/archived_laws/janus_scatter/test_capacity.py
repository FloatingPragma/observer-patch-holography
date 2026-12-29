"""Finite certificates for the six second signs at one Scatter home."""

from collections import Counter
from itertools import combinations, product
from math import prod

from ..janus.law import Page
from ..janus.split_reader.cancel import local_table
from . import law


SIGNS = (-1, 1)
TRIPLES = tuple(product(SIGNS, repeat=3))
WORDS = set(product(SIGNS, repeat=6))


def test_affine_boolean_slices():
    # G = D + O/sqrt(5) is the Gram matrix. A G = sqrt(5) G
    # certifies the five-neighbour sum using integer coefficients.
    table = local_table()
    D, O = (1, 0, 0, -1), (0, 1, -1, 0)
    for row in table:
        near = [i for i, d in enumerate(row) if d == 2]
        assert len(near) == 5
        for j, d in enumerate(row):
            assert sum(D[table[i][j]//2] for i in near) == O[d//2]
            assert sum(O[table[i][j]//2] for i in near) == 5*D[d//2]
    opposite = [row.index(6) for row in table]
    neighbours = [i for i, d in enumerate(table[0]) if d == 2]
    for f in product(SIGNS, repeat=12):
        if len(set(f)) == 1:
            continue
        midpoints = {f[i] + f[j] for i, j in enumerate(opposite)}
        if len(midpoints) == 1:
            assert midpoints == {0}
            assert sum(f[i] for i in neighbours)**2 != 5*f[0]**2


def fair_pairs(words):
    expected = Counter({pair: 2 for pair in product(SIGNS, repeat=2)})
    return all(Counter((w[i], w[j]) for w in words) == expected
               for i, j in combinations(range(6), 2))


def test_all_labels_routes_and_tickets():
    # The reader uses only y. Fix the unused request and verdict in these
    # finite decoder checks, independently of the settlement replays.
    def page(y):
        return Page(y, 0, y, 1)

    for route in SIGNS:
        used = set()
        for u in TRIPLES:
            assert tuple(law.read((0, *map(page, u)))) == u
            turn = 1 if sum(u) > 0 else -1
            v = tuple(u[(k-turn) % 3] for k in range(3))
            words = set()
            for a in TRIPLES:
                b = tuple(v[(i-route) % 3]*a[(i+1) % 3]*a[(i+2) % 3] for i in range(3))
                words.add(a + b)
                assert prod(b) == prod(u)
                pages = [page(y) for pair in zip(a, b, strict=True) for y in pair]
                recovered = tuple(law.read((route, *pages)))
                assert recovered == v
                shift = 1 if sum(recovered) > 0 else -1
                assert tuple(recovered[(i+shift) % 3] for i in range(3)) == u
            assert len(words) == 8 and fair_pairs(words)
            assert words.isdisjoint(used)
            used.update(words)
            for z in words:
                # Equality in the atom bound. Each other squared inner
                # product of the augmented sign vectors must be one.
                for y in WORDS:
                    square = (1 + sum(i*j for i, j in zip(z, y, strict=True)))**2
                    assert square >= 1 + 48*(y == z)
                    if y in words:
                        assert square == 1 + 48*(y == z)
        assert used == WORDS
    assert all(8*(n+1) > 2**n for n in range(6))


def test_all_cyclic_sign_functions():
    # For fixed contact signs, multiplying a column by a constant sign
    # permutes its two values. One label therefore suffices for this test.
    passing = set()
    for values in product(SIGNS, repeat=8):
        f = dict(zip(TRIPLES, values, strict=True))
        words = [a + tuple(f[a[i:] + a[:i]] for i in range(3)) for a in TRIPLES]
        if fair_pairs(words):
            passing.add(values)
    assert passing == {tuple(sign*a[i]*a[j] for a in TRIPLES)
                       for sign in SIGNS for i, j in combinations(range(3), 2)}
    local = [f for f in passing if f[:4] == f[4:]]
    assert len(local) == 2
    assert [f for f in local if f[-1] == 1] == [tuple(y*z for _, y, z in TRIPLES)]
