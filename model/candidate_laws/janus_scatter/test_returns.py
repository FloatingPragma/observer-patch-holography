"""Ordinary opening correlations from a reversible map of measured signs."""

from collections import Counter
from fractions import Fraction
from itertools import product

from ..janus import network
from . import returns


def test_local_polynomials_both_ways():
    # One scattering site with input and output slots in the same order.
    labels = range(3)
    forward, inverse = (returns._rules(labels, back) for back in (False, True))

    def apply(rules, signs):
        values = {0: 1}
        for j, s in enumerate(signs):
            values.update({mask | (1 << j): v*s for mask, v in values.items()})
        return tuple(Fraction(sum(values[m]*c for m, c in rule), 2) for rule in rules)

    for u in product((-1, 1), repeat=3):
        turn = 1 if sum(u) > 0 else -1
        v = tuple(u[(k-turn) % 3] for k in labels)
        assert v == tuple(u[(k-u[k]) % 3] for k in labels)
        assert apply(forward, u) == v
        assert apply(inverse, v) == u


def test_every_ordered_return_and_two_controls():
    # Determine the corner type by walking the cyclic contact order.
    # This enumeration never uses the Walsh polynomials.
    for level in (0, 1):
        near = network.levels()[level][0].across.tolist()
        circuits = {}
        for start, i, d in product(range(len(near)), range(3), (-1, 1)):
            h, k = start, i
            for r in range(1, 7):
                peer = near[h][k]
                j = near[peer].index(h)
                if peer == start:
                    break
                h, k = peer, (j+d) % 3
            assert peer == start and r in (5, 6) and (j+d) % 3 == i
            circuits[start, i, j, r] = d
        assert Counter(k[3] for k in circuits) == Counter({5: 120, 6: 360*level})

        predicted = returns.table(level)
        random = returns.control(level)
        fixed = {d: returns.control(level, d) for d in (-1, 1)}
        for key in product(range(len(near)), range(3), range(3), range(1, 7)):
            r = key[3]
            value = Fraction(1, 16) if r == 5 else Fraction(7, 128)
            assert predicted[key] == (value if key in circuits else 0)
            assert random[key] == (Fraction(1, 2**(r-1)) if key in circuits else 0)
            for d, control in fixed.items():
                assert control[key] == int(circuits.get(key) == d)


def test_home_zero_sixth_return_by_degree():
    cross = returns._cross(1)
    first, a = list(returns._expand(0, returns._rules(cross, True), 2))[-1]
    last, b = list(returns._expand(cross[1], returns._rules(cross, False), 3))[-1]
    assert sum(x*x for x in first.values()) == a*a
    assert sum(x*x for x in last.values()) == b*b
    terms = Counter((mask.bit_count(), Fraction(first[mask]*last[mask], a*b))
                    for mask in first.keys() & last.keys())
    assert terms == {
        (1, Fraction(1, 32)): 1,
        (2, Fraction(1, 128)): 2,
        (3, Fraction(1, 256)): 1,
        (4, Fraction(1, 256)): 1,
    }
