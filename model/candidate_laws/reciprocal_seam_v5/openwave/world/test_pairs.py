"""Test support, rank, sign ambiguity and rejection without any spectral input."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import hypot, pi, sin

import pytest

from . import pairs


def project(table):
    lm, lr, mr = (defaultdict(int) for _ in range(3))
    for (left, middle, right), rate in table.items():
        lm[left, middle] += rate
        lr[left, right] += rate
        mr[middle, right] += rate
    return dict(lm), dict(lr), mr[0, 1], mr[1, 2]


@pytest.mark.parametrize("arm,zeros", [("N", 1), ("P", 2)])
def test_independent_prefix_counts_and_all_columns(arm, zeros):
    inventory = Counter({1: 6, 0: zeros, -3: 3 - zeros})
    allowed = {
        (sum(w[:4]), sum(w[:5]), sum(w))
        for w in product(inventory, repeat=6)
        if Counter(w) <= inventory
    }
    keys = pairs.support(arm)
    assert len(keys) == 26 and keys == tuple(sorted(allowed))
    # A left inverse on every column. Only nonzero cells are sent.
    for hit in keys:
        got = pairs.recover(arm, *project({hit: 1}))
        assert got == {t: int(t == hit) for t in keys}
    full = {t: Fraction(i, 351) for i, t in enumerate(keys, 1)}
    lm, lr, *mr = project(full)
    assert (len(lm), len(lr), len({t[0] for t in keys})) == (13, 17, 6)
    assert pairs.recover(arm, lm, lr, *mr) == full
    floating = {t: float(v) for t, v in full.items()}
    assert pairs.recover(arm, *project(floating)) == pytest.approx(floating, abs=1e-14)


def marked_change(table):
    """With the ordinary histogram stationary, count the switched bins only."""
    total = 0
    for (left, middle, right), weight in table.items():
        other = left + right - middle
        if (middle < 0) != (other < 0):
            w = hypot(pi / 4, (middle**2 - other**2) / 216)
            total += weight * (other - middle) / 3 * (pi / 4 * sin(w) / w) ** 2
    return total


@pytest.mark.parametrize("arm,first", [("N", 0), ("P", 3)])
def test_two_independent_ambiguities_and_sign_sensitivity(arm, first):
    # The two null directions exhaust the kernel. The first two projections
    # have rank at most 13+17-6, and two further cells give rank 26 above.
    for index, left in enumerate((first, 4)):
        tables = []
        for direction in (1, -1):
            table = {}
            for a, b in ((-3, 0), (0, 1), (1, -3)):
                x, y = (a, b) if direction == 1 else (b, a)
                table[left, left + x, left + x + y] = Fraction(1, 4)
                table[left, left + y, left + x + y] = Fraction(1, 12)
                # Within each swap block, the 3:1 balance can be preserved
                # for one ordinary visit by an allowed relative phase.
                w = hypot(pi / 4, ((left + x) ** 2 - (left + y) ** 2) / 216)
                p = (pi / 4 * sin(w) / w) ** 2
                assert 0 < p < 1 - (1 / 2) ** 2
            assert set(table) <= set(pairs.support(arm))
            tables.append(table)
        u, v = map(project, tables)
        assert u[:2] == v[:2]
        assert abs(u[2 + index] - v[2 + index]) == Fraction(1, 6)
        assert u[3 - index] == v[3 - index]
        delta = marked_change(tables[0]) - marked_change(tables[1])
        if left == 0:
            assert delta < -0.055
        else:
            assert delta == 0


def test_inconsistent_inputs_are_rejected():
    lm, lr, a, b = project({(0, 0, 1): 1})
    with pytest.raises(ValueError):
        pairs.recover("N", lm, lr, a - Fraction(1, 10**20), b)
    with pytest.raises(ValueError):
        pairs.recover("N", {}, lr, a, b)
    with pytest.raises(ValueError):
        pairs.recover("N", lm, lr | {(7, 9): 1}, a, b)
    with pytest.raises(ValueError):
        pairs.recover("N", lm, lr, float("nan"), b)
    with pytest.raises(ValueError):
        pairs.support("other")
