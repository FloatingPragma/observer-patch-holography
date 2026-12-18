"""Check each sign and arrival by propagating sets through the received parents."""
import json

from . import diamond_launch
from .latency import packet
from .remote_trips import HERE, KEYS


def test_repeat_launches():
    receipt = json.loads((HERE / 'diamond_launch.json').read_bytes())
    assert receipt == diamond_launch.read()
    assert receipt['n'] == 22680
    assert sum(map(len, receipt['records'].values())) == 74
    for key in KEYS:
        info, _, y, *_ = packet(key)
        parents = [set(row) | {i} for i, row in enumerate(info['neighbors'])]
        rows = receipt['records'][key]
        assert [row['home'] for row in rows] == [
            i for i in range(len(parents)) if y[0, i] and y[13, i]
        ]
        for row in rows:
            origin = row['home']
            assert row['signs'] == y[[0, 13], origin].tolist()
            assert all(abs(sign) == 1 for sign in row['signs'])
            arrived = {origin}
            for k in range(27):
                assert arrived == {i for i, t in enumerate(row['lags']) if t <= k}
                arrived = {i for i, sources in enumerate(parents) if arrived & sources}
            assert len(arrived) == len(parents)


def test_two_way_clock_bound():
    import math
    import numpy as np
    import pytest
    from . import diamond_repeat
    from .test_diamonds import arrivals

    result = json.loads((HERE / 'diamond_repeat.json').read_bytes())
    for key in KEYS:
        r = result[key]
        info, _, y, *_ = packet(key)
        i, j = r['homes']
        a, b = r['launches']
        k = r['gap']
        assert k > 1 and 0 < a < b <= len(y)-k
        assert np.all(np.abs(y[np.ix_([a-1, b-1], [i, j])]) == 1)
        d = arrivals(info)
        assert d[i, j] == d[j, i] == k
        assert r['readings'] == diamond_repeat.run(key)['readings']
        s = b-a
        assert math.exp(s*r['common_rate_cap']) == pytest.approx(k/(k-1))
        assert math.exp((k-1)*r['mean_rate_cap']) == pytest.approx((s+1)/s)
        # With equal offsets a shared distance must lie in both travel bins.
        # The overlap is genuine at a small positive rate, empty for the trial.
        def overlap(g):
            def budget(start, n):
                return sum(math.exp(-g*t) for t in range(start, start+n))
            return max(budget(t, k-1) for t in (0, s)) < min(budget(t, k) for t in (0, s))
        assert overlap(0.) and overlap(.0001)
        assert not overlap(math.log(11/9)/13)
        assert not overlap(r['common_rate_cap'])
        # Enumerate independent early and late waits in the two distance bins.
        # Use summed single-gap budgets instead of the rational enclosure.
        trial = math.log(11/9)/13
        def bins(offset, delay):
            size = k-delay
            gaps = [math.exp(-trial*(offset+t)) for t in range(size)]
            return sum(gaps[:-1]), sum(gaps)
        for fixed, keyname in [(False,'minimum_variable_wait'),(True,'minimum_fixed_wait')]:
            costs = []
            for early in range(k):
                left, right = bins(0, early)
                for late in ([early] if fixed else range(k)):
                    lo, hi = bins(s, late)
                    if max(left, lo) < min(right, hi):
                        costs.append(max(early, late))
            assert min(costs) == r[keyname] == diamond_repeat.minimum_wait(s, k, fixed)
