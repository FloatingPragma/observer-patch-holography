"""Exact witnesses and exclusions for the two Universes credit books."""

from fractions import Fraction as Q
from itertools import product

import pytest

from . import flight_times as ft


def test_four_flights_and_preparation_control():
    assert ft.rate_bounds(ft.FLIGHTS) == (Q(4395, 2219), Q(4448, 2245))
    assert ft.rate_bounds(ft.FLIGHTS, span=0) == (Q(1431, 722), Q(4447, 2245))
    assert ft.rate_bounds(ft.FLIGHTS, error=0)[0] > ft.rate_bounds(ft.FLIGHTS, error=0)[1]
    pooled = sorted((*ft.FLIGHTS, ft.OTHER))
    assert ft.rate_bounds(pooled) == (Q(4395, 2219), Q(1111, 562))
    for rows, span, expected in (
        (ft.FLIGHTS, 0, Q(19551, 17690)),
        (ft.FLIGHTS, 1, Q(8292, 8845)),
        (pooled, None, Q(21255, 16574)),
    ):
        e = ft.minimum_error(rows, span)
        assert e == expected
        a, b = ft.rate_bounds(rows, e, span)
        assert a == b
        a, b = ft.rate_bounds(rows, e - Q(1, 10**9), span)
        assert a > b


@pytest.mark.parametrize("span", [0, Q(1, 3), Q(1861, 2967), Q(2, 3), 1])
def test_construct_conversion_with_positive_legs(span):
    # Assign actual corrections and durations, independently of the bound solver.
    d = min(span, Q(1861, 2967))
    slow, fast = Q(4447 + d, 2245), Q(1431 - d, 722)
    h = (749 * slow - 1481) / (1 + slow)
    points = []
    for row, shift, sign in zip(ft.FLIGHTS, (-1, h, 1, -1), (-1, -1, 1, -1), strict=True):
        assert abs(shift) <= 1
        outward = Q(1 + sign * d, 2)
        assert 0 < outward < 1
        arrival = row.launch + shift + outward
        assert row.back + shift - arrival == 1 - outward
        points.append((row.intake - shift, arrival))
    slopes = [Q(y - v, x - u) for (u, v), (x, y) in zip(points, points[1:])]
    assert slopes == [slow, slow, fast]
    a, b = ft.rate_bounds(ft.FLIGHTS, span=span)
    assert fast / slow == max(1, a / b)


def test_later_receipts():
    last = ft.FLIGHTS[-1]
    window = ft.intake_window(ft.FLIGHTS[:-1], last.launch, last.back)
    assert window == (last.intake, 2783366)
    assert ft.intake_window(ft.FLIGHTS, *ft.NEXT) == (2783566, 2783569)
    assert ft.intake_window(ft.FLIGHTS, *ft.NEXT, wait=1) == (2783566, 2783568)
    assert ft.intake_window(ft.FLIGHTS, *ft.NEXT, wait=3) == (2783566, 2783566)
    assert ft.intake_window(ft.FLIGHTS, *ft.NEXT, wait=4) is None
    assert ft.intake_window(ft.FLIGHTS, *ft.NEXT, error=0) is None
    # A longer launcher interval can accommodate the same four-credit wait.
    assert ft.intake_window(ft.FLIGHTS, ft.NEXT[0], ft.NEXT[1] + 2, wait=4)


def test_all_wait_arm_answers_have_one_common_affine_witness():
    def convert(u):
        return ft.FLIGHTS[0].launch + Q(5878, 2967) * (u - ft.FLIGHTS[0].intake) - Q(2764, 989)

    for t, u, r in ft.FLIGHTS:
        assert any(t - 1 < convert(u + k) < r + 1 for k in (-1, 0, 1))
    start, end = ft.NEXT
    for wait, _, _ in ft.WAITS.values():
        low, high = ft.intake_window(ft.FLIGHTS, start, end, wait)
        for u in range(low, high + 1):
            # One shift for both home 8 stamps, preserving the measured wait.
            assert any(start - 1 < convert(u + k) <= convert(u + k + wait) < end + 1
                       for k in (-1, 0, 1))


def _fits(trips, error):
    """Eliminate the common intercept directly, without assuming any time order."""
    lower, upper = Q(0), None
    for (t, u, _, _), (_, _, v, r) in product(trips, repeat=2):
        # t-e-m(u+e) <= r+e-m(v-e), including each flight paired with itself.
        coefficient, rhs = v - u - 2 * error, r - t + 2 * error
        if coefficient > 0:
            limit = Q(rhs, coefficient)
            upper = limit if upper is None else min(upper, limit)
        elif coefficient < 0:
            lower = max(lower, Q(rhs, coefficient))
        elif rhs < 0:
            return False
    return upper is None or (upper > 0 and lower <= upper)


def test_projection_against_direct_elimination():
    # Include a non-unit return gap, an exact boundary and varying tolerances.
    rows = (ft.Flight(3, 5, 4), ft.Flight(23, 15, 25), ft.Flight(43, 25, 44))
    for error, wait, back in product((0, Q(1, 2), 1), range(6), (64, 67)):
        prior = [(t, u, u, r) for t, u, r in rows]
        window = ft.intake_window(rows, 63, back, wait, error)
        for u in range(20, 52):
            fits = _fits([*prior, (63, u, u + wait, back)], error)
            assert fits == (window is not None and window[0] <= u <= window[1])


def test_later_payment_advances_the_intake_book():
    rows = (ft.Flight(0, 0, 1), ft.Flight(100, 10, 101))
    assert ft.intake_window(rows, 104, 105) == (11, 12)


def test_native_arm_control_and_shared_stamp_error():
    assert ft.native_ratios(28) == (Q(4, 3), 1)
    assert ft.native_ratios(18) == (Q(1, 2), 1)
    assert ft.stretch_limit(*ft.native_ratios(28)) == Q(7, 6)
    assert ft.stretch_limit(*ft.native_ratios(18)) == Q(1, 2)
    assert ft.stretch_limit(Q(1, 2), Q(1, 2)) == 1
    assert ft.flight_sums() == {
        "equalContact": (2, 2),
        "euclidean": (Q(3452734, 10**6), Q(3452736, 10**6)),
        "terminalGram": (Q(2411480, 10**6), Q(2411482, 10**6)),
    }
    assert len(list(ft.resolution())) == 2
    threshold = min(limit for _, _, limit in ft.resolution())
    assert Q(1, 2541) < threshold < Q(1, 2540)
    for first, second, bound in ft.resolution():
        low = Q(ft.Q18[first][1])
        high = Q(ft.Q18[second][0])
        # The middle stamp enters the two differences with opposite signs.
        for e in (bound - Q(1, 10**8), bound, bound + Q(1, 10**8)):
            def extreme(q, choose):
                return choose((q + z - y) / (1 + y - x)
                              for x, y, z in product((-e, e), repeat=3))
            gap = extreme(high, min) - extreme(low, max)
            assert (gap > 0) == (e < bound)
            assert (gap == 0) == (e == bound)


@pytest.mark.parametrize("drift,first,always", [(0, 756, 1245), (Q(1, 1000), 890, 1513)])
def test_local_counter_resolution(drift, first, always):
    # For adjacent bands the lower count of the higher band eventually
    # exceeds the upper count of the lower one, even allowing two lost ticks.
    bands = sorted((Q(a) * (1 - drift), Q(b) * (1 + drift), name)
                   for name, (a, b) in ft.Q18.items())
    cutoff = max(1 + int((2 + l + h) / (h - l))
                 for (_, l, _), (h, _, _) in zip(bands, bands[1:]))
    separate = []
    for n in range(1, cutoff + 1):
        ranges = ft.local_counts(n, drift)
        for lo, hi, name in bands:
            low, high = ranges[name]
            # Eliminate the three unknown phases. A proposed integer b
            # needs b+1 > (n-1)lo and b-1 < (n+1)hi, both strict.
            for b in (low - 1, low, high, high + 1):
                possible = b + 1 > (n - 1) * lo and b - 1 < (n + 1) * hi
                assert possible == (low <= b <= high)
        ordered = [ranges[name] for _, _, name in bands]
        separate.append(all(b < c for (_, b), (c, _) in zip(ordered, ordered[1:])))
    assert separate.index(True) + 1 == first
    assert not separate[always - 2] and all(separate[always - 1:])
    assert always <= cutoff


def test_same_local_counts_can_hide_different_durations():
    assert ft.local_counts(756) == {
        "euclidean": (114, 115), "terminalGram": (117, 118), "equalContact": (119, 120)
    }
    # Concrete counter phases realize the overlap one tick later.
    for name, phase1, phase2 in (("terminalGram", 0, Q(99, 100)),
                                  ("equalContact", Q(99, 100), 0)):
        middle = 757 + phase2
        last = middle + Q(ft.Q18[name][0]) * (middle - phase1)
        assert int(last) - int(middle) == 119
    for n, drift in ((0, 0), (True, 0), (1, -1), (2, 1), (1, 0.001)):
        with pytest.raises(ValueError):
            ft.local_counts(n, drift)


def test_marker_order_and_grid_resolution():
    echo = Q(ft.CENTRAL_ECHO)
    assert ft.marker_schedule() == ((Q("34.684105"), Q("35.410473")), Q("0.205740"))
    # Independent exhaustive scan of the actual handling bands. Check both
    # published marker orders and every grid through the first improved one.
    low, middle, high = ((Q("34.163477"), Q("34.163479")),
                         (Q("35.204731"), Q("35.204733")),
                         (Q("35.616213"), Q("35.616213")))
    assert ft.marker_gaps() == [(low[1], middle[0]), (middle[1], high[0])]
    for n in range(1, 52):
        ticks = [j * echo / n for j in range(n + 1)]
        limit = min(max(min(t - l, h - t) for t in ticks)
                    for l, h in ((low[1], middle[0]), (middle[1], high[0])))
        result = ft.marker_schedule(n)
        assert (result is None) == (limit <= 0)
        if n < 33 or n == 38:
            assert result is None
        if n == 33:
            assert result is not None
        if result is not None:
            assert result[1] == limit
        assert (limit > Q("0.195267")) == (n == 51)
    assert ft.marker_schedule(51)[0] == (47 * echo / 51, 48 * echo / 51)
    for d, e in [(35, Q("35.4")), ft.marker_schedule()[0], ft.marker_schedule(51)[0]]:
        assert low[1] < d < middle[0] <= middle[1] < e < high[0]
    with pytest.raises(ValueError):
        ft.marker_schedule(0)


def test_reject_inapplicable_inputs():
    with pytest.raises(ValueError, match="SHA-256"):
        ft.verify(b"{}")
    with pytest.raises(ValueError, match="one-credit"):
        ft.minimum_error(sorted((*ft.FLIGHTS, ft.OTHER)), span=0)
    for rows in (ft.FLIGHTS[:1], ft.FLIGHTS[::-1], ft.FLIGHTS * 2):
        with pytest.raises(ValueError):
            ft.rate_bounds(rows)
    with pytest.raises(ValueError, match="one-credit"):
        ft.rate_bounds(sorted((*ft.FLIGHTS, ft.OTHER)), span=1)
    with pytest.raises(ValueError, match="Fraction"):
        ft.rate_bounds(ft.FLIGHTS, error=0.5)
    with pytest.raises(ValueError, match="separated"):
        ft.rate_bounds(ft.FLIGHTS, error=360)
    with pytest.raises(ValueError, match="later"):
        ft.intake_window(ft.FLIGHTS, ft.FLIGHTS[-1].back, ft.NEXT[-1])
    with pytest.raises(ValueError, match="Negative"):
        ft.rate_bounds(ft.FLIGHTS, error=-1)
    with pytest.raises(ValueError, match="span"):
        ft.rate_bounds(ft.FLIGHTS, span=2)
    with pytest.raises(ValueError, match="wait"):
        ft.intake_window(ft.FLIGHTS, *ft.NEXT, wait=-1)
