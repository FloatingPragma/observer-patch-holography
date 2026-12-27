"""All autonomous, three-contact cyclic permutations in the biased sign test."""

from fractions import Fraction
from itertools import permutations, product

from . import regular
from .test_regular import by_contact


def rotate(word):
    return word[2:] + word[:2]


def test_biased_class():
    triples = tuple(product((1, 0), repeat=3))  # 1 is the negative sign
    turns = set()
    gaps = set()
    for perm in permutations(triples):
        f = dict(zip(triples, perm, strict=True))
        if not all(f[rotate(x)] == rotate(f[x]) for x in triples):
            continue
        gap = sum(Fraction(2**(3-sum(x)), 27)*(sum(f[x])-sum(x)) for x in triples)
        gaps.add(gap)
        if gap < Fraction(2, 9):
            assert all(sum(x) == sum(f[x]) for x in triples)
            turns.add((f[1, 0, 0].index(1), f[0, 1, 1].index(0)))
    assert turns == set(product(range(3), repeat=2))
    assert gaps == {0, Fraction(2, 9), Fraction(7, 9), 1}


def test_mixed_turns():
    assert list(regular.inventory(turns=(1, 0))) == [
        (1, 3, 1, 6), (2, 18, 1, 18), (3, 318, 12, 66),
        (4, 6159, 95, 342), (5, 144288, 764, 5550),
    ]
    assert list(regular.inventory(6, (0, 1))) == [
        (1, 3, 3, 2), (2, 6, 1, 6), (3, 26, 4, 8),
        (4, 141, 12, 24), (5, 885, 47, 66), (6, 5552, 141, 206),
    ]


def test_echo_on_a_pair():
    start = ((0, 0, 2), (1, -1, 0), (1, -1, 2), (2, -1, 0), (3, -1, 1), (4, -1, 1))
    assert regular.displacement(246, start, (1, 0)) == (-1, 0)
    state = start
    for r in range(246):
        state = by_contact(state, r % 2 == 0, (1, 0))
    assert state == [(x-1, y, k) for x, y, k in start]


def test_all_reversible_two_tag_turns():
    """Follow an isolated sign in the actual chart coordinates over six steps."""
    offsets = regular.OFFSETS
    moving = set()
    for perm in permutations((0, 1)):
        for turns in product((-1, 0, 1), repeat=2):
            distances = set()
            for start in range(3):
                for tag in (0, 1):
                    k, b = start, tag
                    x = y = 0
                    for r in range(6):
                        k, b = (k+turns[b]) % 3, perm[b]
                        dx, dy = offsets[k]
                        x += dx if r % 2 else -dx
                        y += dy if r % 2 else -dy
                    assert (k, b) == (start, tag)
                    distances.add(max(abs(x), abs(y), abs(x+y)))
            assert len(distances) == 1
            if distances != {0}:
                assert distances == {3}
                moving.add((perm, turns))
    assert moving == {((1, 0), (1, -1)), ((1, 0), (-1, 1))}
