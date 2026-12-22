"""Pin both late and silent readings, and check the surface alternative."""

import json

import numpy as np

from ..refinement import chart
from . import paths, response


def test_all_sources_and_a_single_source():
    result = response.report()
    assert result == json.loads(response.OUT.read_text())
    assert len(result["rows"]) == 144
    summary = result["total"]
    assert summary["multiple"] == [
        {"right": 5858, "late": 6, "short": 184},
        {"right": 5864, "short": 184},
        {"right": 5470, "late": 374, "missing": 20, "short": 184},
    ]
    assert summary["at12"][0] == {"right": 140, "short": 4}
    for first, all_ in zip(summary["single"], summary["multiple"], strict=True):
        assert first["early"] == 598
        assert first["right"] + 598 == all_["right"]
        assert sum(first.values()) == sum(all_.values()) == 6048


def test_surface_and_relay_ties():
    info = next(iter(paths.controls().values()))[0]
    dist, bins = response.shell(info)
    m = chart.maps(info)
    assert dist.shape == (120, 42)
    np.testing.assert_array_equal(bins + 1, m["ring"])
    for scale in (1 - response.EPS, 1 + response.EPS):
        surface = scale * response.RHO * m["angle"]
        np.testing.assert_array_equal(bins, np.ceil(surface / response.STEP))
    assert np.any(
        bins != np.ceil(2 * response.RHO * np.sin(m["angle"] / 2) / response.STEP)
    )


def test_an_unread_future_gain_cannot_affect_an_earlier_answer():
    info = next(iter(paths.controls().values()))[0]
    _, bins = response.shell(info)
    events = np.zeros((6, 120), bool)
    events[4, [78, 80, 40, 44, 105]] = True
    expected = response.predict(bins, 5, 78, events)
    assert expected[28] == expected[40] == 5
    for t in range(5, 7):
        truncated = response.predict(bins, 5, 78, events[:t])
        np.testing.assert_array_equal(expected <= t, truncated <= t)
    assert response.predict(bins, 5, 78, events, True)[28] > 5
