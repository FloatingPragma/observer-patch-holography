"""Cross the waiting-free counterexample by summing walks and racing echoes."""
from itertools import product

import pytest

from ...janus.fields.transit.erasure import contacts
from .barrier import arrivals, interval, relays


@pytest.mark.parametrize("n", (20, 80))
def test_withheld_commitment(n):
    assert interval(n) == (2530, 2580)
    near = contacts(n)
    for b in (650, 671, 673, 700):
        cost = relays(n, b)
        for i, row in enumerate(near):
            for slot, j in enumerate(row):
                assert 500 < cost[i][slot] <= 1000
                assert cost[i][slot] == cost[j][near[j].index(i)]
        # Reversal of a walk into home 0 gives a walk starting there.
        walks = [(0, 0)]
        for expected, records in zip((840, 1680, 1880+b, 3530),
                                     arrivals(near, cost, 4), strict=True):
            walks = [(j, length+cost[i][slot]) for i, length in walks
                     for slot, j in enumerate(near[i])]
            assert max(length for _, length in walks) == expected
            assert max(records[0]) == expected


def test_extra_race():
    def order(b, i, j, count, other):
        costs = (b, 840, 530)
        diff = count*costs[i]-other*costs[j]
        return (diff > 0)-(diff < 0)

    for i, j, k, l in product(range(3), range(3), range(1, 5), range(1, 5)):
        assert order(671, i, j, k, l) == order(673, i, j, k, l)
    assert order(671, 0, 1, 5, 4) == -1
    assert order(673, 0, 1, 5, 4) == 1


@pytest.mark.parametrize(("n", "entries"), ((20, 6), (80, 12)))
def test_even_cross_home_order_for_the_pair(n, entries):
    def ranks(b):
        runs = arrivals(contacts(n), relays(n, b), entries)
        times = [t for rows in runs for row in rows for t in row]
        rank = {t: i for i, t in enumerate(sorted(set(times)))}
        return [rank[t] for t in times]

    assert ranks(671) == ranks(673)
