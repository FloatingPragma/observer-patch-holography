"""The delay detector and the complete or coarsened local register."""

from math import log
import json
from pathlib import Path

import numpy as np

from . import pair_entropy as m
from ...runner import check


def test_contrasts():
    raw = json.loads(Path(m.__file__).with_suffix(".json").read_text())
    check(m.read(), raw)
    weights = np.asarray(raw["weights"]) / 84
    np.testing.assert_allclose(np.sum(weights), 1, rtol=0, atol=1e-15)
    ref = np.asarray(raw["reference"])
    np.testing.assert_allclose(
        ref[1:-1], np.tile([0.25, 0.6, 0.075, 0.075], (7, 1)), rtol=0, atol=5e-14
    )
    mat = np.array([[0, 0], [-71, -51], [76, 66], [-5, -15]]) / 4200
    for item in raw["panels"]:
        x, y = item["first"], item["second"]
        dp = mat @ [x, y]
        for sign, key in [(1, "positive"), (-1, "negative")]:
            observed = np.asarray(item[key])
            np.testing.assert_allclose(
                weights @ (observed - ref), sign * raw["step"] * dp, rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(observed[:, 0], 0.25, rtol=0, atol=1e-13)
            assert (
                abs(
                    sum(p for p, _ in m.launch(x * sign * m.STEP, y * sign * m.STEP))
                    - 1
                )
                < 1e-14
            )
        assert abs(item["duration"] - m.d.G * dp[3]) < 1e-13
        assert abs(item["full_entropy"] + log(8) * dp[1]) < 1e-13
        assert abs(item["binary_entropy"] - log(37 / 3) * dp[3]) < 1e-13
    _, _, same_cost, same_entropy = raw["panels"]
    assert abs(same_cost["duration"]) < 1e-13
    assert same_cost["full_entropy"] > 0.0267
    assert abs(same_entropy["full_entropy"]) < 1e-13
    assert same_entropy["duration"] > 0.00213
    # The two simple settings refute any proportionality even with errors.
    slope_radius = 1e-5 / m.STEP
    a = mat[[1, 3]]
    assert abs(np.linalg.det(a)) > np.sum(abs(a)) * slope_radius + 2 * slope_radius**2
