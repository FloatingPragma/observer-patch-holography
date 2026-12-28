"""Observe a paid path without treating its service index as a timestamp."""

import sys
from fractions import Fraction
from itertools import combinations

import pytest

from .experiments.paired_ticks import bounds, receipts


def test_reports_and_unknown_next_mark():
    summary = receipts.analyze(receipts.load())
    forecast = summary["forecast"]
    assert forecast["cases"] == forecast["tickets"] == 47
    assert forecast["reports"] == forecast["prefix_ceiling"] == 45
    assert forecast["misses"] == [68, 105] and forecast["constant_510"] == 35
    assert sum(case["hits"] for case in summary["pairs"].values()) == 1337


def test_bad_delivery_fails_before_comparison():
    bank = receipts.load()
    row = bank["records"][42]
    words = row["words"][98]
    row["words"][98] = words[:4] + "fc" + words[6:]
    with pytest.raises(AssertionError):
        receipts.follow(bank, row)


def test_all_clock_bounds():
    for name, paths in bounds.menus(receipts.load()):
        bounds.search(paths, bounds.LIMITS[name])


def test_closed_form_twelve_clock_bound():
    # The long tick at each home contains exactly the indicated short ticks.
    # This proves the analytic comparison independently of the packing search.
    group = dict(bounds.menus(receipts.load()))["twelve"][0]
    a = [34, 82, 283, 338]
    b = [401, 466, 610, 778]
    c = [1652, 1277]
    d = [350, 409]
    short = {}
    long = {}
    for s in a + b + c + d:
        i, j, k = receipts.positions(group, s)
        assert (j - i == 1) != (k - j == 1)
        short[s], long[s] = ((i, j), (j, k)) if j - i == 1 else ((j, k), (i, j))
    for block, extra in [(a, b + c + d), (b, c + d), (c, a), (d, b)]:
        for i, s in enumerate(block):
            left, right = long[s]
            assert {t for t, (x, y) in short.items() if left < x < y < right} == set(
                block[i + 1 :] + extra
            )

    def product(n):
        t = 1 + Fraction(bounds.SCALE, n)
        return (t**8 - 1) * (t**2 - 1)

    lower = bounds.LIMITS["twelve"]
    assert product(lower) > 1 > product(lower + 1)
    assert bounds.gamma_floor(lower) > Fraction(43277, 1000)
    assert bounds.gamma_floor(4 * bounds.SCALE) == 21


def test_lightlike_and_timelike_transfers_preserve_every_reading():
    from .experiments.four_body_field import planes

    assert planes.replay() == (1710, 203826, 42416, 844, 620)


def test_lost_null_contact_is_detected():
    from .experiments.four_body_field import planes

    arm = planes.read("records")[3]
    chart = planes.read("plane-null")[3]
    # Stretch time for every event. The order and station clock fit survive,
    # but a verifier checking only causal order would miss every lost null link.
    for point in chart[2]:
        point[0] *= 1000001
        point[1] *= 1000000
        point[2] *= 1000000
    with pytest.raises(AssertionError, match="internal payment is not null"):
        planes.verify(arm, chart)


def test_pack_against_subsets():
    # Include adjacent, intersecting and repeated inner ticks.
    for path in ([0, 1, 1, 1, 0], [0, 2, 1, 2, 1, 0], [2, 1, 0, 1, 2, 1, 0, 2, 2, 0]):
        weights = {s: s + 1 for s in path}
        edges = [
            (i, j, s)
            for i, s in enumerate(path)
            for j in range(i + 1, len(path))
            if s == path[j] and s not in path[i + 1 : j]
        ]
        expected = weights.copy()
        for i, j, s in edges:
            inside = [e for e in edges if e[0] > i and e[1] < j]
            for n in range(1, len(inside) + 1):
                for picks in combinations(inside, n):
                    if all(a[1] <= b[0] for a, b in combinations(picks, 2)):
                        expected[s] = max(
                            expected[s], sum(weights[e[2]] for e in picks)
                        )
        assert bounds.pack([path], weights) == expected


def test_bad_brackets_rejected():
    # The only inner tick forces the outer weight to cover at least two.
    path = [[0, 1, 1, 0]]
    with pytest.raises(AssertionError):
        bounds.check(path, 100000, {0: 0, 1: 0}, {0: 1, 1: 2})
    with pytest.raises(AssertionError):
        bounds.check(path, 100000, {0: 1, 1: 1}, {0: 1, 1: 2})
    with pytest.raises(AssertionError):
        bounds.check(path, 100001, {0: 1, 1: 1}, {0: 2, 1: 1})


@pytest.mark.skipif(sys.platform != "linux", reason="Native C11 check on Linux")
def test_clock_replay_and_live_counterexample():
    from .experiments.paired_ticks import acquire, instruments, returns

    assert acquire.acquire() == receipts.load()
    assert instruments.challenge() == [(2, 2, 2, True), (2, 2, 3, False)]
    for ((a, b, c), (d, e, f)), ratio in zip(returns.replay(), (9, 12), strict=True):
        assert (e - d) * (c - b) == ratio * (b - a) * (f - e)
