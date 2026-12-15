"""An explicit sweep eigenvalue −1 column for regional_scale on stock 001122.

Extend the eight words below by the sign of the common colour permutation.
Normalize by 12. Reflection fixes the column. In each matching precisely one
pair is odd in every joint odd/even component, since the commuting odd
projectors sum to one on this column. Every even pair has turn 1 and every
odd pair has turn −i. Thus either full matching alone acts by −i, and all
the tested probabilities repeat even between the two stops. Common colour
rotations commute with this calculation.
"""

from fractions import Fraction
from itertools import permutations


def parity(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def test_regional_minus():
    seeds = {
        "001212": -3,
        "001221": -1,
        "010122": 3,
        "010221": 1,
        "011022": -1,
        "011202": 1,
        "012021": 1,
        "012102": 1,
    }
    v = {
        tuple(p[int(c)] for c in word): parity(p) * a
        for p in permutations(range(3))
        for word, a in seeds.items()
    }
    words = set(permutations((0, 0, 1, 1, 2, 2)))
    assert len(v) == 48 and sum(a * a for a in v.values()) == 144
    assert all(v[w[::-1]] == a for w, a in v.items())

    def twice_odd(w, i, j):
        y = list(w)
        y[i], y[j] = y[j], y[i]
        return v.get(w, 0) - v.get(tuple(y), 0)

    for matching in ((1, 3), (0, 2, 4)):
        for w in words:
            assert sum(twice_odd(w, i, i + 1) for i in matching) == 2 * v.get(w, 0)

    for a, b, c in ((1, 2, 3), (4, 3, 2)):

        def odd(i, j):
            return Fraction(sum(z * twice_odd(w, i, j) for w, z in v.items()), 2 * 144)

        left, middle, far = odd(a, b), odd(b, c), odd(a, c)
        # The commutator correction is purely imaginary antisymmetric
        # in this real preparation. Equivalently test both ordered turns
        # explicitly using 2T v = (v + S v) − i(v − S v).
        for active, idle in (((a, b), (b, c)), ((b, c), (a, b))):
            re = {w: 2 * v.get(w, 0) - twice_odd(w, *active) for w in words}
            im = {w: -twice_odd(w, *active) for w in words}

            def swap(w):
                y = list(w)
                i, j = idle
                y[i], y[j] = y[j], y[i]
                return tuple(y)

            twice_later = Fraction(
                sum(h[w] * (h[w] - h[swap(w)]) for w in words for h in (re, im)),
                4 * 144,
            )
            assert odd(*active) + twice_later == left + middle + far
        # Alternator = C(2C−3I)/9 for C the sum of the three odd tests.
        norm2 = sum(
            sum(twice_odd(w, *e) for e in ((a, b), (b, c), (a, c))) ** 2 for w in words
        )
        alternate = (Fraction(norm2, 2 * 144) - 3 * (left + middle + far)) / 9
        assert (left, middle, far, alternate) == (
            Fraction(1, 2),
            Fraction(2, 3),
            Fraction(1, 6),
            Fraction(1, 9),
        )
