"""Independent lower bounds on trial ray durations, conditional on the supplied geometry."""

import json
import numpy as np
from . import relay, impulse, angular, sky


def test_interval_and_paths():
    profiles = json.loads((impulse.HERE / "radar.json").read_bytes())
    cases = json.loads((impulse.HERE / "relay.json").read_bytes())
    xyz = sky.round_chart(angular.chart(3)[0]).xyz
    angle = 2 * np.arcsin(np.linalg.norm(xyz[105] - xyz[260]) / 2)
    L = profiles["L"]
    for k, data in cases.items():
        row = data["chart"]
        p = profiles["cases"][k]
        np.testing.assert_allclose(angle, row["angle"])
        checked = relay.native(p, L, angle)
        assert checked["separates"] == (k != "L3-2804")
        assert row["separates"] == checked["separates"]
        fine = relay.predict(p, L, data["fine"]["angle"], row["last"])
        assert fine["grow_lower"] > 1 > fine["shrink_upper"]
        assert fine["launch"] == row["start"]
        assert row["deadline"] - row["start"] == 97
        if not checked["separates"]:
            continue
        # For a trial excursion in [x_i,x_{i+1}], use the smaller radial
        # variation and the larger shell when bounding the entire path.
        x = np.linspace(0, 3.5, 1001)
        low = 45 - x[1:]
        high = 45 + x[1:]
        # The slow contribution including r is concave on the shell
        # (a*L >= 2*r). Take its minimum at one of the two endpoints.
        assert p["slow"] * L >= 2 * high.max()

        def slow_ruler(r):
            return r - L * p["slack"] / 4 * np.exp(p["slow"] * (1 - L / r))

        w = np.minimum(slow_ruler(low), slow_ruler(high)) - L * np.exp(
            p["fast"] * (1 - L / high)
        )
        assert np.min(np.hypot(2 * x[:-1], angle * w)) > 7
        assert (
            angle * (45 - L * p["slack"] / 2 * np.exp(p["slow"] * (1 - L / 45)))
            < checked["shrink_upper"]
            < 7
        )
        assert row["0"]["both"] == row["1279"]["both"] == 0
        assert row["any_home"]["total"] > 0
