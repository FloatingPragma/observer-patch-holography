"""Independent forward model and geometric checks on the guide contour."""

import json
from math import pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import end_records as er
from . import rim_radar as r

OUT = json.loads((r.HERE / "rim_radar.json").read_bytes())


def test_replay():
    assert r.make() == OUT
    assert (
        OUT["source"]["manifest_sha256"]
        == "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
    )


def test_direct():
    # Independently propagate each monitored branch with the registered
    # generator and sort only the terminal outcome names into survey order.
    sector, order, U = er.apparatus()
    start = sector.launch()
    first = U @ start
    mask = er.selections(sector, 152)
    words = np.stack([first, *(mask * first)])
    future = np.linalg.matrix_power(U, 4)
    p = (abs(words @ future.T) ** 2)[:, order]
    assert np.min(p) > 2.50e-5
    for team in OUT["predictions"]:
        assert team["min_lower"] > 2.50e-5
        assert np.max(abs(team["rates"] - p)) < team["max_error"] < 6.17e-8
    assert (abs(mask * start) ** 2).sum(axis=1).tolist() == [0, 1, 0]
    assert len({tuple(w[1:]) for w in sector.words}) == 20


def test_count():
    assert OUT["max_radius_above_threshold"] < 0.993453
    for team in OUT["surveys"]:
        assert team["proper_area"][0] > 11.57
        assert min(team["radial"][1:]) > 0.99999
        assert team["control_area"] < 11.5
        assert team["held"][0] > 1.617
        assert team["at_control"] < 1.171 and team["at_pivot"] < 1.605
        for visible, n in [(team["visible"], 20), (team["control_visible"], 13)]:
            assert r.completions(visible) == n
    assert OUT["min_slack_even_control"] > 0.45


def test_integrated_geometry():
    areas = []
    for k in np.linspace(0, 0.5, 11):
        t, a = r.shell(k)

        def density(z, k=k):
            return 4 * pi * (sin(z * sqrt(k)) / sqrt(k) if k else z) ** 2

        volume = quad(density, 0, t)[0]
        assert abs(volume - r.V) < 1e-10 and t * a <= 3 * volume + 1e-10
        areas.append(a)
    assert max(np.diff(areas)) < 0


def test_disagree():
    # A physically independent range at the changed curvature would
    # prevent this selection of the high-area class.
    team = json.loads((r.HERE / "turn_survey.json").read_bytes())["home_records"][0]
    for x in team["direct"]:
        if x["pair"] == [291, 153]:
            x["reading"] = 1.171
    with pytest.raises(ValueError, match="Transverse"):
        r.contour(team)
