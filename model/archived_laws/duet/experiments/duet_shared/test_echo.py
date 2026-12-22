"""Independent checks for clocks on one transferable half."""

from math import comb

import numpy as np
import pytest

from model.candidate_laws.duet.openwave.row_04 import pulse

from . import echo, echo_clocks as clocks, flight, pulses


def test_archived_duet_from_two_deliveries():
    public, meta = pulse.delivered()
    payments, links = echo.archive()
    assert meta["recipients"] == 20
    assert meta["events"] == 27149
    assert len(payments) == 103
    _, legs = pulse.itinerary(public)
    ordered = list(echo.ordered(reversed(sorted(payments, key=repr)), 0))
    assert len(ordered) == sum(v["moves"] for v in legs.values())
    for i, (start, end) in enumerate(ordered):
        if i:
            assert start.home == ordered[i - 1][1].home
            assert start.tick > ordered[i - 1][1].tick
        assert end.home in links[start.home]
    trips = echo.excursions(payments, 0)
    assert len(trips) == 84
    values = [clocks.evaluate(t, links, clocks.RHO) for t in trips]
    assert sum(v["faces"] for v in values) == 16468
    assert sum(v["dwell"] for v in values) == 18303
    assert sum(v["zeros"] for v in values) == 3
    assert sum(v["face_gain"] for v in values) == pytest.approx(99.2076, abs=0.0001)


def test_matching_on_local_ticks_repeated_and_nested():
    m = echo.Mark
    payments = [
        (m(0, 100, 4, 10), m(1, 2, 0, 0)),
        (m(1, 6, 3, 0), m(2, 30, 2, 8)),
        (m(2, 43, 14, 8), m(1, 21, 12, 4)),
        (m(1, 22, 12, 4), m(0, 104, 7, 10)),
        (m(0, 120, 22, 10), m(1, 26, 13, 6)),
    ]
    assert echo.excursions(payments[::-1], 0) == [
        echo.Trip((1, 2, 1), (13,), 4, 9),
        echo.Trip((0, 1, 2, 1, 0), (4, 13, 1), 0, 3),
        echo.Trip((1, 0, 1), (16,), 2, 1),
    ]
    with pytest.raises(AssertionError):
        list(echo.ordered(payments[1:], 0))


def enumerate_counts(n, sender, both, limit):
    """Sum all event orderings before departure, conditional on n holder marks."""
    holder = clocks.HOLDER
    rate = 1 + holder + sender - both
    pn = holder**n / (1 + holder) ** (n + 1)
    prob = []
    for k in range(limit):
        # j double marks, n-j holder only and k-j sender only
        total = 0
        for j in range(min(k, n) + 1):
            t = n + k - j
            ways = comb(t, j) * comb(t - j, n - j)
            total += (
                ways
                * both**j
                * (holder - both) ** (n - j)
                * (sender - both) ** (k - j)
                / rate ** (t + 1)
            )
        prob.append(total / pn)
    return np.array(prob)


def test_summing_possible_orders_including_coincidences():
    route, dwell = (0, 1, 2, 1, 0), (4, 2, 1)
    p = clocks.prediction(route, dwell, [{1}])
    for key, rate, joint in (
        ("faces", clocks.FACE, 0),
        ("loads", clocks.LOAD, clocks.JOINT),
    ):
        dist = np.ones(1)
        for h, n in zip(route[1:-1], dwell, strict=True):
            dist = np.convolve(
                dist, enumerate_counts(n - 1, rate, joint if h == 1 else 0, 96)
            )[:96]
        if key == "faces":
            actual = clocks.negative_binomial(95, sum(dwell), clocks.RHO)
        else:
            actual = [clocks.load_probability(v, *p["classes"]) for v in range(96)]
        np.testing.assert_allclose(actual, dist, rtol=1e-11)
        assert np.arange(96) @ dist == pytest.approx(p[key])
        assert (np.arange(96) - p[key]) ** 2 @ dist == pytest.approx(
            p[key[:-1] + "_var"]
        )


@pytest.mark.parametrize("name", flight.LAWS)
def test_empty_control_and_tamper(tmp_path, name):
    (tmp_path / name).mkdir()
    r = pulses.release((tmp_path, (name, "empty", 0, 261007000)))
    assert echo.replay(tmp_path, r) == 2048
    with pytest.raises(ValueError, match="digest"):
        echo.packet(tmp_path, dict(r, sha256="0" * 64))
