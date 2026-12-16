"""How long must the shared binary detector follow one release?"""

from fractions import Fraction as Q
import json
from math import comb

import numpy as np
from scipy.linalg import expm

from . import clock_coverage as clocks
from . import reply_span as replies
from . import spatial_gap


def test_three_seat_deadlines():
    data = json.loads(clocks.OUT.read_bytes())
    seats = clocks.guides()[5, 21352][2:5]
    assert seats == [1596140380, 1596140374, 1596140505]
    r = [data["reports"][str(k)] for k in seats]
    start = 2 * max(row[0][0] for row in r)
    ends = [h - arrival[0] for h, arrival in zip(data["horizons"], r[-1], strict=True)]
    assert (start, ends[0], min(ends)) == (5148, 11380, 5246)
    cost = sum(2 * max(t) for t in replies.TIMES)
    assert cost == 16 and min(ends) - start == 98
    assert [t // cost for t in (min(ends), ends[0] - start, min(ends) - start)] == [
        327,
        389,
        6,
    ]


def shared_gates(f):
    """Still pay all parked links on the full eight-seat sector."""
    src = next(
        s
        for s in json.loads(clocks.GUIDE.read_bytes())["sources"]
        if s["entry"] == 21352 and s["group"] == 5
    )
    setting = next(
        s for s in src["settings"] if s["pattern"] == "uniform" and s["f"] == f
    )
    assert src["path_priorities"][-5:-3] == [11, 12]
    sector, order = spatial_gap.guide(src, setting)
    sites = src["path"][-6:-3]
    live = order[2:5]
    turns = []
    for edge, goal in zip(zip(sites, sites[1:]), replies.guide(f)[1], strict=True):
        u = expm(-1j * sector._generator([sector.edges.index(edge)]))[:, live]
        assert np.linalg.norm(u[order[[0, 1, 5, 6, 7]]]) < 1e-14
        turns.append(u[live])
        ratio = turns[-1] @ goal.conj().T
        np.testing.assert_allclose(ratio, np.eye(3) * ratio[0, 0], rtol=0, atol=1e-13)
    return turns[1] @ turns[0]


def below(n, cutoff, p):
    """Exact binomial probability of fewer than cutoff successes."""
    return sum(comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(cutoff))


def test_shared_sector_and_decision():
    for panel in json.loads(replies.OUT.read_bytes())["panels"]:
        F = shared_gates(panel["field"])
        for case, x in zip(panel["cases"], replies.launches(F), strict=True):
            p = [replies.history(F, x, t) for t in replies.TIMES]
            for a, b in zip(p, case["records"], strict=True):
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-13)
        a, b = [case["records"] for case in panel["cases"]]
        for i in (1, 2):
            assert a[i][2] - 0.000005 > 0.1556 and b[i][2] + 0.000005 < 0.09425

    # Count the third scheduled first-hit bin on both long schedules.
    assert below(640, 79, Q(".15560")) < Q(".00916")
    assert 1 - below(640, 79, Q(".09425")) < Q(".00870")


def test_information_even_with_early_restart():
    # Remove idle initial sweeps and fold odd writes onto preceding even ones.
    # These four maximal all-miss paths include every possible prefix.
    rho = Q("0.9972")
    for field in (-1, 0):
        F = shared_gates(field)
        for times in ((0, 1, 2, 3), (0, 1, 3), (0, 2, 3), (0, 3)):
            a, b = [
                list(map(Q, replies.history(F, x, times))) for x in replies.launches(F)
            ]
            paid = 0
            for i, stop in enumerate(times):
                x, y = (r[i] / sum(r[i:]) for r in (a, b))
                if stop <= 1:
                    assert abs(x - y) < Q("1e-12")
                    continue
                # Allow 10^-6 error at each informative conditional probability.
                eps = Q("1e-6")
                xy = (x - eps) * (y - eps)
                nn = (1 - x - eps) * (1 - y - eps)
                assert xy > 0 and nn > 0
                assert (rho ** (2 * (2 * stop - paid)) - xy - nn) ** 2 < 4 * xy * nn
                paid = 2 * stop
    assert 1 - rho**196 < (2 * Q(".826") - 1) ** 2


def test_release_and_eighth_write():
    lo, hi = Q(".39625"), Q(".20862")
    for field in (-1, 0):
        F = shared_gates(field)
        plus, minus = [replies.history(F, x, (0, 4)) for x in replies.launches(F)]
        np.testing.assert_allclose([plus[0], minus[0]], 1 / 3, atol=1e-13, rtol=0)
        assert Q(minus[1]) - Q(".000005") > lo
        assert Q(plus[1]) + Q(".000005") < hi

    # Retain every fresh launch, even a free hit that stops immediately.
    assert 8 * 12 <= 98
    short = below(32, 12, Q(2, 3))
    assert short < Q(".000188")
    hits_minus = 1 - below(12, 6, lo * Q(3, 2))
    misses_plus = below(12, 6, hi * Q(3, 2))
    assert (short + (1 - short) * (hits_minus + misses_plus)) / 2 > Q(".846")

    # No free restarts, eight writes reserved even on a release hit.
    assert 130 * 8 <= 5246
    assert below(130, 39, lo) < Q(".009")
    assert 1 - below(130, 39, hi) < Q(".009")
