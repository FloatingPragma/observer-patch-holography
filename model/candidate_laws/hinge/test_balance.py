"""Integer checks from releases, including a pure four-link contrast."""

from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from . import balance as b
from . import law
from .screen import Screen


@pytest.fixture(scope="module")
def data():
    return list(b.panel())


def test_local_current_and_meter_control():
    for level in range(4):
        s = Screen(level)
        raw = law.opening(s, 881)
        pages = b.receipts(s, raw)
        energy, counts = b.audit(s, pages)
        _, _, q = law.settle(s, raw)
        assert np.array_equal(energy, 3 * q**2)
        assert np.array_equal(counts, q - 3)
        broken = pages.copy()
        broken[5, 1, 2] += 1
        with pytest.raises(ValueError, match="local balance"):
            b.audit(s, broken)


def test_released_power_and_one_cell_reference(data):
    totals = {selected: int(power.sum()) for selected, _, power, _, _ in data}
    assert len(totals) == 2048
    baseline = totals[frozenset()]
    assert baseline == 540
    for a in ((0, 1), (0, 2), (1, 3)):
        assert totals[frozenset([a])] - baseline == 42
    assert totals[frozenset([(0, 1), (0, 2)])] - baseline == 90
    assert totals[frozenset([(1, 3), (0, 2)])] - baseline == 84
    assert Counter(int(row[3][0]) for row in data) == {0: 512, 1: 1024, 2: 512}
    for sign in (1, -1):
        e, q, k, ds, kl = b.compare(data, [0], "incident", sign)
        assert q == 0 and e == Fraction(3 * sign, 16) and k == e / 3
        assert ds * sign > 0 and 0 < kl < 1 / 64


def test_shared_edge_term(data):
    hist = Counter(tuple(row[3][:2]) for row in data)
    assert len(hist) == 7 and hist[1, 1] == 512
    for _, _, _, d, _ in data:
        u, v = (int(x) - 1 for x in d[:2])
        assert 2 + u * u + v * v - u * v == (2 if hist[tuple(d[:2])] == 512 else 3)
    for sign in (1, -1):
        for region in [[0], [1]]:
            assert b.compare(data, region, "outer", sign)[:3] == (0, 0, 0)
        assert b.compare(data, [0, 1], "outer", sign)[:3] == (0, 0, Fraction(-sign, 32))


def test_all_quadratic_wave_moments_miss_the_three_cell_change(data):
    w = np.array([b.parity(row[0]) for row in data], dtype=np.int64)
    words = np.stack([row[4].ravel() for row in data])
    assert words.shape == (2048, 480) and w.sum() == 0
    assert words.dtype == np.int64 and int(abs(words).max()) ** 2 * len(data) < 2**63
    assert not (w @ words).any()
    assert not ((words.T * w) @ words).any()
    assert sum(all(d[i] == 1 for i in (2, 0, 1)) for _, _, _, d, _ in data) == 256
    for sign in (1, -1):
        e, q, k, ds, kl = b.compare(data, [2, 0, 1], "parity", sign)
        assert e == q == 0 and k == Fraction(-sign, 64)
        assert ds * sign < 0 and kl > 0


def test_three_cell_prediction_from_first_and_fourth_triplets(data):
    # Compare the measured reference multiplicities against a separate
    # quadratic meter and two one-bit readings. No preparation tags enter.
    region = [2, 0, 1]
    freq = Counter(tuple(row[3][region]) for row in data)
    assert len(freq) == 15 and freq[1, 1, 1] == 256
    s = Screen(0)
    for _, _, _, d, pages in data:
        # The outside meter reads one copy of each cell's outgoing word.
        first = pages[0, s.across[region, 0], s.back[region, 0]]
        early = abs(first) // 3 - 3
        assert np.array_equal(early, d[region])
        key = tuple(d[region])
        expected = 3 if freq[key] == 256 else 4
        assert len(data) == freq[key] * 2**expected
        assert b.regional_cost(early) == expected
        assert b.regional_cost(d[region]) == expected
        end_sign = (-1) ** int(pages[3, 2, 0] % 2 + pages[3, 1, 0] % 2)
        assert end_sign == (-1) ** int(d[2] + d[1])


def test_single_receiver_clock_and_missing_comparison(data):
    screen = Screen(0)
    earliest = {}
    local = []
    for _, _, _, d, pages in data:
        target = b.regional_cost(d[[2, 0, 1]])
        a, c = pages[:2, 0]
        assert b.cost_at_cell_zero(a, c, screen) == target
        earliest.setdefault(tuple(a), set()).add(target)
        local.append(b.cost_at_cell_zero(pages[6, 0], pages[7, 0], screen))
    assert {3, 4} in earliest.values()
    assert Counter(local) == {3: 256, 4: 1792}
    assert all(x == b.regional_cost(row[3][[2, 0, 1]]) for x, row in zip(local, data))
