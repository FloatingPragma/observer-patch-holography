"""Independent direction, timing, and exclusion checks on the 922 pair."""

from math import acos, cos, hypot, sin, sqrt

import numpy as np
import pytest

from . import geometry as g


@pytest.fixture(scope="module")
def data():
    return g.report()


def test_normalized_homes_and_meeting(data):
    info, _ = g.opening()
    _, verts = g.chart.bearings(info)
    x, y = g.HOMES
    assert set(info["faces"][x]) & set(info["faces"][y]) == {5, 30}

    def direction(ids):
        v = sum(verts[j] for j in ids)
        return v / np.linalg.norm(v)

    a, b = [direction(info["faces"][i]) for i in (x, y)]
    m = direction([5, 30])
    assert data["site"] == 27 and data["theta"] == pytest.approx(0.35495878645)
    for field, p, q in [
        ("distance", a, b),
        ("first_site_to_home", a, m),
        ("first_site_to_home", m, b),
    ]:
        theta = acos(p @ q)
        assert data["surface"][field] == pytest.approx(g.RHO * theta)
        assert data["flat_chord"][field] == pytest.approx(2 * g.RHO * sin(theta / 2))
        assert data["curved"][field] == pytest.approx(
            acos(1 - g.RHO**2 * (1 - cos(theta)))
        )


def test_static_extrema(data):
    assert (2 * 2**-22 + 2e-9) / 0.07 < g.EPS
    for model in ("curved", "flat_chord", "surface"):
        row = data[model]
        h = row["first_site_to_home"]
        assert row["min_loss_at_b1"] > 0.0017
        assert row["max_static_b"] < 0.077
        assert hypot(
            1 - g.EPS, row["distance"] * row["max_static_a_over_T"]
        ) == pytest.approx(1, abs=1e-14)
        for after, key in [
            (h, "first_site_max_a_over_T"),
            (row["via_remaining_sites_min"], "via_remaining_sites_max_a_over_T"),
        ]:

            def needed(scale):
                return hypot(1 - g.EPS, h * scale) + after * scale

            limit = row[key]
            assert needed(0.99999 * limit) < 1 < needed(1.00001 * limit)
            assert limit < g.EPS / after
        assert row["first_site_max_a_over_T"] == pytest.approx(
            g.EPS * (1 - g.EPS / 2) / h
        )
        assert row["via_remaining_sites_max_a_over_T"] < 1.35e-5


def test_nonconstant_profile(data):
    # Saturate the weighted inequality in the limit r=0 outside the active window.
    distance = data["curved"]["distance"]
    speed = distance / 6
    peak = g.peak_floor(distance, 6)
    assert 1040 < peak < 1041
    assert (1 - sqrt(1 - speed**2)) * 6 / peak == pytest.approx(g.EPS, abs=1e-15)
    assert data["curved_peak_if_Q_at_most"] > 1038
    assert data["curved_mean_G_times_T_squared_min"] > 18708
    assert data["curved_mean_G_first_site_min"] > 27902
    with pytest.raises(ValueError):
        g.peak_floor(distance, distance / 2)


def test_compressed_visits(data):
    trial = data["serial_example"]
    assert data["checked_bins_per_mask"] == 5040
    assert trial["slots"] == 121
    assert trial["max_leg_speed"] < 4e-4
    assert trial["loop_speed"] / trial["a_over_T"] == pytest.approx(0.630)
    assert trial["pre_kick_proper_time_lower"] >= 1 - g.EPS
