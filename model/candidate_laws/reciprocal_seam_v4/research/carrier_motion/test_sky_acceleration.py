"""Sky observables and shared order are different data."""

import json

import numpy as np
import pytest

from . import shared_patch as patch
from . import sky_acceleration as sky
from .test_motion import saved


def test_all_first_cone_entries():
    """Check all histories by independent numerical lookup at the limiting radius."""
    record = patch.make()
    assert json.loads(json.dumps(record)) == saved("shared_patch")
    panel = json.loads(patch.PANEL.read_bytes())
    p = np.asarray(record["fit"]["positions_milli"]) / 1000

    def eta(n):
        return -patch.LIMIT * np.expm1(-n / patch.LIMIT)

    times = [eta(np.arange(n + 1)) for n in record["productive_ticks"]]
    pairs = 0
    for i, s in enumerate(times):
        for j, t in enumerate(times):
            if i == j:
                pairs += len(s) * (len(s) - 1) // 2
                continue
            first = np.searchsorted(t, s + np.linalg.norm(p[i] - p[j]))
            expected = np.arange(len(s)) + panel["direct_records"][i][j]
            np.testing.assert_array_equal(first, np.minimum(expected, len(t)))
            pairs += int(np.sum(len(t) - first))
        distance = np.linalg.norm(p[i] - p[7])
        start = eta(record["fit"]["extra_time_index"])
        assert start < distance
        first = np.searchsorted(s, distance + start)
        assert first == panel["extra_home"]["arrivals"][i]
        pairs += len(s) - first
    assert record["fit"]["causal_pairs"] == pairs == 2910676142
    with pytest.raises(ValueError, match="margin"):
        patch.check(panel, horizon=10**9)


def test_candle_offsets_and_correlated_errors():
    z = np.array([0.03, 0.07, 0.31, 0.7, 0.75])
    hel = z + np.array([0.001, -0.001, 0, 0, 0])
    m = 5 * np.log10((1 + hel) * np.log1p(z)) + 24
    m[2:4] += 0.12
    m[-1] -= 10
    data = {
        "CID": np.arange(5),
        "zHD": z,
        "zHEL": hel,
        "m_b_corr": m,
        "IS_CALIBRATOR": np.array([0, 0, 0, 0, 1]),
    }
    # Equal weights in each band. A common zero point drops out of the variance.
    a = sky.compare(data, 0.04 * np.eye(5))
    data["m_b_corr"] = m - 1.9
    b = sky.compare(data, 0.04 * np.eye(5) + 0.13)
    assert a == b
    assert a["difference_mag"] == 0.12 and a["sigma_mag"] == 0.2
    assert a["light_curves"] == [2, 2]


def test_ruler_and_all_bins():
    result = sky.ruler()
    assert result == saved("sky_acceleration")["DESI_DR2"]
    low, _ = result["normalized_DV"]
    lo = result["low_z"]
    assert low * (lo * np.log1p(lo) ** 2 / (1 + lo)) ** (1 / 3) == pytest.approx(
        7.94167639
    )
    assert len(result["radial"]) == 6
    for row in result["radial"]:
        assert row["minus_low"][0] == pytest.approx(row["normalized_DH"][0] - low)
    assert result["radial"][2]["minus_low"][0] > 2
    assert result["radial"][-1]["minus_low"][0] < -3


def test_prepared_scale_and_lag_bounds():
    # The gate is a proposed inverse clock rate. Keep its errors on both
    # occurrences of the middle gain and on the two timing measurements.
    record = saved("joint_time")
    e = record["gain_tolerance"]
    for panel in record["panels"].values():
        a, b, c = panel["trigger"]
        rec = panel["scan"]["1000"]
        u, v, _ = rec["lag"]
        du, dv, _ = rec["lag_error"]
        rmin, rmax = (a - e) / (b + e), (a + e) / (b - e)
        smin = (b - e) / (c + e)
        assert c > e and 1 < rmin < rmax < 8 / 5
        assert smin > 3 > rmax**2
        assert 0 < v - dv < v + dv < 2 * (u - du)
        assert np.log(rmax) / (u - du) < np.log(smin) / (v + dv)
        # An increasing rate can give coasting over unequal optical lags.
        t = np.array([0.0, u, u + v])
        k = 7 * np.exp(1.3 * t)
        np.testing.assert_allclose(np.diff(np.log(k)) / np.diff(t), 1.3)
