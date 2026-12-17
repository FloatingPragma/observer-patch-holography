"""Finite checks on the two-panel comparison and its scope."""

import json

import numpy as np
import pytest

from . import range_panels as p


def sample():
    return json.loads((p.r.HERE / "range_panels.json").read_bytes())


def test_directions_and_error_bound():
    rng = np.random.default_rng(2107)
    X = rng.normal(size=(18, 3))
    Y = X + rng.normal(size=X.shape) / 6
    V, W = p.differences(X), p.differences(Y)
    z = p.score(V, W, 10**7)
    # Independent centring calculation rather than explicit paired sums.
    A, B = X - X.mean(0), Y - Y.mean(0)
    h = (A.T @ B + B.T @ A) / (len(X) - 1)
    l = np.linalg.eigvalsh(h)[0]
    assert z["lower"] - 1e-6 < l < z["upper"] + 1e-6
    assert z["relative_lower"] > 0.9
    for a in [X, Y]:
        a[:, 2] = 0
        assert p.score(p.differences(X), p.differences(Y), 10**7)["lower"] <= 0
    assert p.score(V, -W, 10**7)["upper"] < 0


def test_all_sites_held_and_flat_control():
    x = p.pilot.pilot_frame()
    D = ((x[:, None, :] - x[None, :, :]) ** 2).sum(2)
    mask = np.array([0, 8])
    orig = p.pair(x, *mask, D, D)[0]
    np.testing.assert_allclose(orig, np.tile(x[0] - x[8], (2, 1)), atol=1e-11)
    # Withhold both endpoint positions and all target-to-target entries.
    x[mask] = np.nan
    D[np.ix_(mask, mask)] = np.nan
    np.testing.assert_allclose(p.pair(x, *mask, D, D)[0], orig, atol=1e-11)
    with pytest.raises(ValueError, match="Flat"):
        p.projections(np.ones((4, 3)), np.ones((6, 4)))
    result = p.replay()
    assert result == sample()["v4"]
    for row in result["squares"].values():
        assert row["minimum_panel_singular"] > 0.18
        assert row["agreement"]["lower"] > 0.09271
        assert row["largest_interpanel_residual"] < 3e-10
        assert row["reversed_order"]["upper"] < 0
    assert all(
        row["agreement"]["upper"] < 1e-8
        for row in result["without_internal_echoes"].values()
    )


def test_blind_odd_threshold_and_channel_groups():
    stations = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ],
        float,
    )
    x = np.random.default_rng(342).normal(size=(4, 30, 8, 7))
    data = 10 + x
    row, left, right, _ = p.radio_panels(data, stations, 0)
    data[::2, 1::2] += 2
    other, L, R, _ = p.radio_panels(data, stations, 0)
    assert row["odd_column_medians"] == other["odd_column_medians"]
    assert not np.array_equal(left, L)
    np.testing.assert_array_equal(right, R)


def test_radios_and_diagnostics():
    w = sample()
    assert w["archive_sha256"] == p.r.SHA and w["echo_sha256"] == p.r.digest(p.ECHO)
    assert w["data_columns"] == 3360
    for key, panels in w["radio"].items():
        assert len(panels) == 2
        for col in panels:
            assert not set(col["left_channels"]) & set(col["right_channels"])
            all_data = col["all"]
            selected = col["screened"]
            a = key in ("climb", "circle")
            assert all_data["agreement"]["pairs"] == 5460
            assert (all_data["lower_with_half_unit_errors"] > 0) == a
            assert (all_data["agreement"]["lower"] > 0) == a
            assert all_data["reversed_pairing"]["upper"] < 0
            assert (selected["lower_with_half_unit_errors"] > 0) == (key != "straight")
            if a:
                assert all_data["lower_with_half_unit_range_and_station_errors"] > (
                    5058 if key == "climb" else 569
                )
                assert (
                    min(
                        q["relative_lower"]
                        for q in all_data["scheduled_reference"].values()
                    )
                    > 0.4
                )
                assert all_data["agreement"]["relative_lower"] > 0.065
