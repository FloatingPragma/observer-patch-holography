"""Check which signed axes generate the entire supplied port response."""

from itertools import combinations
from collections import Counter

import numpy as np
from flint import fmpz_mat

from .native_hand import motor, frames, wiring
from . import native_hand


def rank(a, b):
    # Multiplication on pairs of integer coordinates, phi^2=1+phi.
    matrix = np.block([[a, b], [b, a + b]])
    n = fmpz_mat(matrix.tolist()).rank()
    assert n % 2 == 0
    return n // 2


def growth(i, j):
    # Word columns of length exactly one, two, ... in the setting space.
    x = np.eye(12, dtype=object)[:, [i, j]]
    y = np.zeros_like(x)
    a, b = x, y
    ranks = []
    centre = []
    for n in range(5):
        ranks.append(rank(a, b))
        centre.append(
            rank(
                np.column_stack((a, np.ones(12, dtype=int))),
                np.column_stack((b, np.zeros(12, dtype=int))),
            )
            == ranks[-1]
        )
        if n == 4:
            break
        left, right = [], []
        for k in (i, j):
            c, d = motor.A0[k, :12, :12], motor.A1[k, :12, :12]
            left.append(c @ x + d @ y)
            right.append(d @ x + (c + d) @ y)
        x, y = np.column_stack(left), np.column_stack(right)
        a, b = np.column_stack((a, x)), np.column_stack((b, y))
    return tuple(ranks), tuple(centre)


def test_all_axis_pairs():
    closed = Counter()
    for i, j in combinations(range(12), 2):
        levels, centre = growth(i, j)
        if j == frames.opposite[i]:
            assert levels == (2,) * 5 and not any(centre)
        else:
            assert levels == (2, 3, 5, 8, 12) and centre == (False,) * 4 + (True,)
        closed[levels[-1]] += 1
    assert closed == {2: 6, 12: 60}

    for level, expected in enumerate(({3: 20}, {3: 56, 2: 24}, {3: 216, 2: 104})):
        _, _, chart = wiring(level)
        counts = Counter(
            sum(j != frames.opposite[i] for i, j in combinations(t, 2)) for t in chart
        )
        assert counts == expected


def multiply(x, y):
    a, b = x
    c, d = y
    return a @ c + b @ d, a @ d + b @ c + b @ d


def bracket(x, y):
    return tuple(a - b for a, b in zip(multiply(x, y), multiply(y, x), strict=True))


def test_direct_nested_brackets():
    # Independent calculation. Use the actual 13 by 13 responses without
    # reducing a commutator to a column of settings.
    for j in (1, 2, 3):
        ab = [(motor.A0[k].astype(object), motor.A1[k].astype(object)) for k in (0, j)]
        current = ab
        words = []
        for _ in range(5):
            words.extend(current)
            current = [bracket(x, y) for x in ab for y in current]
        a, b = (np.stack([w[k].ravel() for w in words], axis=1) for k in range(2))
        assert rank(a, b) == (2 if j == frames.opposite[0] else 12)


def test_pulse_hypotheses():
    # Bound the exact skew generators entry by entry with phi < 2.
    row_sums = (abs(motor.A0) + 2 * abs(motor.A1)).sum(axis=2)
    assert row_sums.max() == 12 and 0 < motor.P - motor.phi < 0.013
    assert not motor.A1.sum(axis=0).any()
    total = motor.A0.sum(axis=0)
    assert np.array_equal(total @ total @ total, -(12**3) * total)
    for k in frames.ports:
        assert (
            np.max(abs(native_hand.pulse(k, 1) @ native_hand.pulse(k, -1) - np.eye(13)))
            < 1e-12
        )
