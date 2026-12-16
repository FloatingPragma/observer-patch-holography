"""The reference can be sampled after the flight, whatever the hidden rank."""

from fractions import Fraction as F
from itertools import combinations

import numpy as np
import pytest

from . import reference_centre as c


def test_every_placement_and_all_six_shells():
    # Direct literal layouts, without using any propagated terminal amplitudes.
    for k in (2, 3):
        rows = []
        holes = []
        for neutral in combinations(range(10), k):
            for lower in combinations(sorted(set(range(10)) - set(neutral)), 4 - k):
                q = np.ones(10, int)
                q[list(neutral)] = 0
                q[list(lower)] = -3
                for v in neutral:
                    rows.append(q)
                    holes.append(v)
        assert len(rows) == 2520
        charge = np.array(rows)
        holes = np.array(holes)
        ask, missing, upper = c.questions(charge)
        assert np.all(charge[np.arange(len(rows)), np.maximum(ask, 0)][ask >= 0] == 0)
        median = 4 + (holes < 5)
        distance = abs(np.arange(10) - median[:, None])
        actual = np.array([(charge * (distance == r)).sum(1) for r in range(6)]).T
        for a in (F(2, 3), F(1)):
            # A matched neutral pair gives odd only for unlike labels, then half.
            hit = np.array(
                [
                    a / 2 if i == v else (1 - a) / 2 if i >= 0 else F(0)
                    for i, v in zip(ask, holes, strict=True)
                ],
                dtype=object,
            )
            weights = hit * c.vacancy_score(1, a) + (1 - hit) * c.vacancy_score(0, a)
            assert np.array_equal(upper + weights[:, None] * (missing - upper), actual)


def test_blind_and_reversed_launch_controls():
    with pytest.raises(ValueError):
        c.vacancy_score(1, F(1, 2))
    for name in "NP":
        for t in [11, 20]:
            assert not any(map(any, c.predictions(name, t, F(1, 2))))
            spare = c.predictions(name, t, F(2, 3))
            pure = c.predictions(name, t, F(1))
            assert pure == [[3 * x for x in r] for r in spare]
            assert max(map(abs, pure[2])) <= F(1, 10**8)
        first, rev, _ = c.predictions(name, 11, F(2, 3))
        assert abs(first[0] - rev[0]) > F(28 if name == "N" else 225, 10000)
