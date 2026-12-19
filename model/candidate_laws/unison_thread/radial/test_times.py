"""Two-sided timing checks on the actual order, with counterfactual controls."""

import json
import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from . import clock_bound, order, queue_check, sky, stations, times


def saved(name, panel):
    return json.loads((sky.HERE / (name + ".json")).read_bytes())[panel]


@pytest.mark.parametrize("panel", sky.KEYS)
def test_arrivals(panel):
    info, writes, sites, data = order.read(panel)
    result = times.report(panel)
    expected = saved("times", panel)
    assert result["access"] == expected["access"]
    assert result["aligned"] == pytest.approx(expected["aligned"])
    rows = np.repeat(np.arange(len(info["faces"])), 3)
    cols = np.ravel(info["neighbors"])
    links = csr_matrix((np.ones(len(rows)), (rows, cols)))
    dist = shortest_path(
        links, indices=order.HOMES, unweighted=True, directed=False
    ).astype(int)
    for k, row in enumerate(result["access"]):
        d = dist[k]
        np.testing.assert_array_equal(d, times.delay(info["neighbors"], order.HOMES[k]))
        # Every one-hop step gains at most one write of prefix transit.
        assert np.min(d[cols] + 1 - d[rows]) == 0
        assert row["fixed"]["backwards"] == 0 and row["fixed"]["ties"] == 0
        assert row["drop"] > 2
        early, late = row["witness"]
        for label, place, arrival in (early, late):
            assert place == sites[label - writes[0]]
            assert arrival == label + d[place] <= info["passes"]
        assert early[2] - late[2] == row["drop"]
        assert not (np.diff(data[:, k], axis=0) < 0).any()
    n = sky.directions(info, True)[sites, :3]
    power = float((1 - (n[:-1] * n[1:]).sum(axis=1)).sum())
    assert power == pytest.approx(result["aligned"]["inverse_increase"])
    assert result["stationary"]["inverse_increase"] == 0
    assert result["aligned"]["max_error"] < 1e-12


def test_all_orders_from_short_delivery():
    info, tape, _, _ = sky.run.receive(sky.KEYS["phase"], 1279, sky.run.HERE / "phase")
    _, writes, sites, actual = order.read("phase")
    vac, homes = queue_check.independent(info, tape["lab"], sites, writes)
    np.testing.assert_array_equal(vac, actual)
    np.testing.assert_array_equal(homes, stations.read("phase"))
    edges, orders = order.links(info, tape["lab"])
    np.testing.assert_array_equal(order.trace(edges, orders, sites, writes), actual)
    broken = homes.copy()
    broken[0, 0, 1] = -1
    with pytest.raises(ValueError):
        stations.validate(broken)


@pytest.mark.parametrize("panel", sky.KEYS)
def test_selected_pairs_and_stationary_angle(panel):
    info, dates, sites, data = order.read(panel)
    directions = sky.directions(info, True)[:, :3]
    result = clock_bound.report(panel)
    for k, r in enumerate(result["origins"]):
        expected = saved("clock_bound", panel)["origins"][k]
        assert r["rate_pair"] == expected["rate_pair"]
        assert r["minimum_square"] == pytest.approx(expected["minimum_square"])
        assert r["impossible"] == expected["impossible"] > 0
        assert r["necessary_shift"] > 0
        common = np.broadcast_to(directions[0], directions.shape)
        control = clock_bound.score(
            dates, sites, data[:, k], common, info["passes"], r["home"]
        )
        assert control["impossible"] == 0
        assert control["upper_rate"] == r["upper_rate"] < 1
        (_, a, p, f), (_, b, q, g) = r["pair"]
        chord = np.sqrt(2 - 2 * directions[a].dot(directions[b]))
        for mult in (0.0, 0.999, 1.001):
            err = r["necessary_shift"] * mult
            res = (1 + q - p + 2 * err) * (1 + g - f + 2 * err) - max(
                0, (f - p) / 2 - 1 - err
            ) * max(0, (g - q) / 2 - 1 - err) * chord**2
            assert (res < 0) == (mult < 1)
        assert r["forward_min_rate"] > 0


@pytest.mark.parametrize("panel", sky.KEYS)
def test_reciprocal_clocks(panel):
    data = stations.read(panel)
    result = stations.score(data)
    assert result == saved("stations", panel)
    assert result["product"] < 1
    for k, ref in enumerate(("reference_0", "reference_1279")):
        item = result[ref]
        other = data[:, 1 - k]
        # Read the opposite history alone to recover each access bracket.
        for t, p, f in item["witness"]:
            assert np.flatnonzero(other[:, 1] <= t)[-1] == p
            assert np.flatnonzero(other[:, 0] >= t)[0] == f
        # Verify the claimed global minimum by exact integer comparisons.
        p, f = data[item["first"] : item["last"] + 1, k, :].astype("i8").T
        for span in range(1, len(p)):
            products = (1 + p[span:] - p[:-span]) * (1 + f[span:] - f[:-span])
            assert products.min() * item["denominator"] >= item["numerator"] * span**2


def test_possible_identical_inertial_clocks():
    # A reference comparison of two equal clocks with a fixed travel time
    # of 3.5 writes, reported in bins at integer local writes.
    t = np.arange(130)
    bounds = np.column_stack([np.maximum(-1, t - 4), np.minimum(len(t), t + 4)])
    result = stations.score(np.stack([bounds, bounds], axis=1))
    assert result["product"] > 1 and result["necessary_half_width"] == 0


@pytest.mark.parametrize("panel", sky.KEYS)
def test_delayed_station_clocks(panel):
    data = stations.read(panel)
    result = stations.followup(panel)
    assert result == saved("relay", panel)
    speed = result["maximum_static_range"]
    skew = (result["arrive_0"]["minimum"] - result["arrive_1279"]["minimum"]) / 2
    for k in (0, 1):
        nominal = speed + (-1) ** k * skew
        t = np.arange(len(data))
        first = data[:, k, 1]
        completed = np.where(
            first < len(data), first, np.maximum(len(data), t + nominal)
        )
        assert np.array_equal(np.minimum(completed, len(data)), first)
        assert (np.diff(completed) >= 0).all()
        wait = completed - t - nominal
        assert wait.min() == 0 and wait.max() <= result["required_extra"]
        # Each reported ancestor is exactly the last launch whose delayed
        # message arrived. T+1 here means no access by active stop.
        actual = np.searchsorted(t + nominal + wait, t, side="right") - 1
        np.testing.assert_array_equal(actual, data[:, 1 - k, 0])
        assert np.any((first < len(data)) & (first - t < nominal + 0.1))
    for minimum, x in result["long_spans"].items():
        assert x["product"] < 1
        for ref in ("reference_0", "reference_1279"):
            a, b = x[ref]["witness"]
            assert b[0] - a[0] >= int(minimum)


@pytest.mark.parametrize("panel", sky.KEYS)
def test_inertial_tolerance(panel):
    from fractions import Fraction
    from . import tolerance

    result = tolerance.verify(panel)
    assert result == saved("tolerance", panel)
    upper = Fraction(result["upper"])
    lower = Fraction(result["lower"])
    assert 1 < lower <= upper < 2
    assert upper - lower <= Fraction(5, 7622)
    data = stations.read(panel)
    rays = [tuple(map(Fraction, z)) for z in result["rays"]]
    with pytest.raises(ValueError, match="violates"):
        tolerance.collinear(data, rays, upper - Fraction(1, 1000000))
    # Stationary clocks with integer bins and uniform delay.
    t = np.arange(50)
    times = np.stack([np.maximum(-1, t - 4), np.minimum(len(t), t + 4)], axis=1)
    assert (
        tolerance.collinear(
            np.stack([times, times], axis=1), [(Fraction(7, 2), Fraction(1))] * 2, 0
        )
        == 0
    )
    assert tolerance.certify(t, (1, 2, 3)) == 0
    t[7] += 2
    with pytest.raises(ValueError, match="unsupported"):
        tolerance.certify(t, (1, 2, 3))
    assert tolerance.certify(t, (6, 7, 8)) == 2
