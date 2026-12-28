"""Check integer transfers and a separate calculation on contacts."""
from collections import Counter
from fractions import Fraction as F
from math import lcm

import numpy as np

from . import nine_doors as lab


def test_arbitrary_balances():
    for values in ((9,)+(0,)*8, (3, 0, 0)*3, (1,)+(0,)*8,
                   (F(2, 3), -1, 0, F(-1, 9), 2, 0, 0, 0, 0)):
        expected = tuple(F(2, 9)*sum(values)-x for x in values)
        assert lab.balance(values) == lab.balance(values, reverse=True) == expected
        assert sum(x*x for x in values) == sum(y*y for y in expected)
        assert lab.balance(expected) == values
        assert lab.scale(values) == lcm(*(x.denominator for x in (*values, *expected)))


def test_all_impulse_origins():
    # Independent repeated squaring instead of the walk counter.
    for level, counts in enumerate([{6: 20}, {46: 60, 54: 20}]):
        near = lab.contacts(level)
        n = len(near)
        m = np.zeros((n, n), dtype=np.int64)
        m[np.arange(n)[:, None], near] = 1
        power = np.eye(n, dtype=np.int64)
        k = n
        while k:
            if k % 2:
                power = (power@m) % 3
            k //= 2
            m = (m@m) % 3
        sizes = lab.witnesses(near)
        assert Counter(sizes) == counts
        assert np.count_nonzero(power, axis=0).tolist() == sizes


def test_through_five_exchanges():
    for level in (0, 1):
        near = lab.contacts(level)
        n = len(near)
        rows = [(0,)*9 for _ in near]
        rows[0] = (1,)+(0,)*8
        previous = [int(i == near[0][0]) for i in range(n)]
        for t in range(5):
            totals = list(map(sum, rows))
            assert lcm(*(x.denominator for x in totals)) == 3**t
            required = lcm(*(lab.scale(row) for row in rows))
            assert required == 3**(t+2)
            predicted = [F(2, 3)*sum(totals[j] for j in row)-previous[i]
                         for i, row in enumerate(near)]
            direct = lab.exchange(near, rows)
            assert direct == lab.exchange(near, rows, reverse=True)
            assert sum(x*x for row in direct for x in row) == 1
            assert list(map(sum, direct)) == predicted
            assert lcm(*(x.denominator for row in direct for x in row)) == required
            rows, previous = direct, totals



def test_indivisible_input():
    from itertools import combinations

    # A single incoming unit at door 0. Every legal first move transfers
    # its complete offer to a different door. No further move is legal.
    incoming = (1,)+(0,)*8
    for j in range(1, 9):
        offer = tuple(int(i == j) for i in range(9))
        combined = [x+y for x, y in zip(incoming, offer, strict=True)]
        assert max(combined)-min(combined) == 1
        assert offer[0] == 0
    exact = lab.balance(incoming)
    assert exact[0] == F(-7, 9)
    # Adding a uniform permutation of the final combined amounts can
    # correct the mean only by paying the predicted excess square cost.
    all_offers = [tuple(int(i in high)-incoming[i] for i in range(9))
                  for high in combinations(range(9), 2)]
    assert tuple(F(sum(row), 36) for row in zip(*all_offers)) == exact
    assert F(sum(y*y for row in all_offers for y in row), 36) == 1+F(14, 9)
