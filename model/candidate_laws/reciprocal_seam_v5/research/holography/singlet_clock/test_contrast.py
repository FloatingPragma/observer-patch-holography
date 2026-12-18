"""Exact singlet contrast and its scope."""

from collections import Counter
from itertools import permutations

from . import contrast as c


def test_singlet_character():
    assert c.certificate() == [90, -120, -15, 20, 30]
    assert sum(c.weights()) == 5
    assert sum(abs(k) for k in c.weights()) == 275


def test_cycle_counts_match_individual_sharp_names():
    cases = {}
    for p in permutations(range(6)):
        cases[c.cycles(p)] = p
    assert len(cases) == 11
    for kind, p in cases.items():
        counts = Counter()
        for shape in c.PATTERNS:
            for word in c.words(shape):
                counts[shape] += int(tuple(word[j] for j in p) == word)
        assert sum(counts[shape]*w for shape, w in c.PATTERNS.items()) == c.fixed(kind)
    # Loss of one bank destroys normalization on the certain event.
    assert sum(c.weights()[:-1]) != 5
