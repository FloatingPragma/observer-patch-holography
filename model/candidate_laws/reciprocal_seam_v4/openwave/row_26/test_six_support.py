"""Fewest nonzero pairings among contrasts invisible in a common launch basis.

Write a contrast as Bx with B injective on five real coordinates. For selective
response scale (o,q) to a unit vector. At minimum support these two constraints
and the zero rows of Bx have rank five. Otherwise some nonzero direction
preserving them changes a nonzero coefficient, which we can then kill as well.
So three chosen zeros suffice to enumerate all minima. For a nonzero contrast
with both responses zero the rank must similarly be four (otherwise choose
an independent kernel direction), so two chosen zeros suffice. Counts below
are of independent row choices, not of distinct normalized preparations.
"""

from collections import Counter
from itertools import combinations

import numpy as np
from sympy import Matrix, Rational

from . import six_way as s


def support(v):
    return len(v.todok())


def test_minimum_pairing_support():
    contrasts = Matrix.hstack(
        *(s.contrast((0, *jk)) for jk in combinations(range(1, 6), 2))
    )
    b = Matrix.hstack(*contrasts.columnspace())
    assert b.shape == (15, 5) and s.gram(8).rank() == 15
    assert s.gram(2).rank() == 10 and (s.gram(2) * b).is_zero_matrix
    a = s.steady()
    h = a[[0, 3], :] * b
    assert h.rank() == (a * b).rank() == 2

    selective = (Counter(), Counter())
    for rows in combinations(range(15), 3):
        system = Matrix.vstack(h, b[list(rows), :])
        if system.det(method="domain-ge"):
            answers = b * system.inv(method="DM")[:, :2]
            for j in range(2):
                selective[j][support(answers[:, j])] += 1
    assert selective == ({10: 336, 12: 72},) * 2

    dark = Counter()
    for rows in combinations(range(15), 2):
        kernel = Matrix.vstack(h, b[list(rows), :]).nullspace()
        if len(kernel) == 1:
            dark[support(b * kernel[0])] += 1
    assert dark == {8: 21, 12: 36, 13: 48}

    for name, v in s.controls().items():
        assert (s.gram(2) * v).is_zero_matrix
        o, _, _, q = a * v
        assert (o != 0) == (name == "fixed_score")
        assert (q != 0) == (name == "fixed_pressure")
        assert support(v) == (min(dark) if name == "null" else min(selective[0]))


def test_pooled_null_can_change_one_sided_records():
    # Reflection flips this contrast, annihilating the pooled observables.
    v = s.controls()["null"]
    mirror = [
        s.PAIRS.index(tuple(sorted((5 - j, 5 - i) for i, j in links)))
        for links in s.PAIRS
    ]
    assert v[mirror, :] == -v
    assert (s.steady() * v).is_zero_matrix
    weights = np.array(v.T, dtype=object) @ s.effects()
    probe = s.w.probes()[:, :, 4:6]  # twice the left score and twice P12
    for age, expected in enumerate(
        ((0, 0), (0, 0), (0, Rational(5, 384)), (Rational(5, 256), Rational(11, 768)))
    ):
        if age:
            probe = s.w.cycle(probe)
        assert not np.any(weights @ probe[1])
        assert tuple((weights @ probe[0])[0] / (729 * 2 * 32**age)) == expected
