"""Independent noise, source, normalization and optical controls."""

import json
from math import pi

import numpy as np
import pytest
from scipy.integrate import quad

from . import cones, light, sky


@pytest.mark.parametrize("panel", sky.KEYS)
def test_charges_against_whole_sky(panel):
    expected = json.loads((sky.HERE / "cones.json").read_bytes())[panel]
    current = cones.report(panel)
    assert current["source"] == expected["source"]
    info, y, _ = sky.read(panel)
    z = sky.directions(info, True)
    keep, q, _ = sky.source(info)
    assert expected["first"] == keep[0] + 1 and expected["last"] == keep[-1] + 1
    # Reconstruct the predictor with address lists and a second harmonic basis.
    vacant = z[q.argmin(axis=1)]
    positive = np.stack([z[row > 0].sum(axis=0) for row in q])
    initial = (np.asarray(info["initial_loads"]) - 1) @ z
    stationary = positive - vacant[0] - initial
    moving = positive - vacant - initial
    cov = 3 * z.T @ (3 * z - z[np.asarray(info["neighbors"])].sum(axis=1))
    eig, vec = np.linalg.eigh(cov)
    for k, mean in [("residual", moving), ("stationary_vacancy", stationary)]:
        np.testing.assert_allclose(y.shape, mean.shape)
        chi = np.sum(((y - mean) @ vec) ** 2 / eig)
        assert chi == pytest.approx(expected[k]["q"], abs=1e-7)
        assert current[k] == pytest.approx(expected[k], abs=1e-7)
    assert current["log_ratio"] == pytest.approx(expected["log_ratio"], abs=1e-7)
    assert (current["log_ratio"] > 0) == (panel == "confirm")
    assert current["residual"]["df"] == len(q) * 8
    assert 0.01 < current["residual"]["high"] < 0.99
    # The optical contrast admits arbitrary time-independent offsets.
    mass = cones.carriers(moving + np.arange(8), y + np.arange(8), cov)
    assert mass == pytest.approx(expected["carriers"], abs=1e-10)
    assert mass["mass_term"] * 2 == mass["current_floor"]
    assert (mass["mass_term"] > 0) == (panel == "confirm")
    assert cones.carriers(moving, np.ones_like(y), cov)["mass_term"] == 0
    assert current["carriers"] == pytest.approx(mass, abs=1e-10)
    avg = np.mean(np.sum((moving * light.C) ** 2, axis=1)) / (4 * pi)
    assert avg == pytest.approx(expected["mean_power"])
    for k in ("inner", "outer"):
        for field in ("mean_low", "mean_high", "J", "epsilon", "mean_first_derivative"):
            assert current[k][field] == pytest.approx(expected[k][field], rel=1e-10)
    assert current["inner"]["mean_low"] > 3.99 * current["outer"]["mean_high"]


def test_two_shells_and_breakdown():
    assert quad(cones.slope, 0, 1)[0] == pytest.approx(1)
    assert not cones.bound(0.25, 1, 1e7)["small"]
    assert cones.ray(0.25, 0)["slope_loss"] == pytest.approx(0, abs=1e-13)
    for a in (0.25, 0.5):
        j = quad(lambda x: (cones.slope(x / a - 1) / a) ** 2 / x, a, 2 * a)[0]
        assert j == pytest.approx(cones.coefficient(a), rel=1e-12)
        for h in (1e-6, 4e-5, 0.001, 0.01):
            eps = h * j
            assert eps < 0.25
            sample = cones.ray(a, h)
            assert eps <= sample["slope_loss"] <= eps / (1 - 2 * eps)
            assert 1 - 2 * eps < sample["end_radius"] < 1
            # Scaling both lengths by two and h by four preserves the derivative.
            if a == 0.25:
                assert sample["slope_loss"] == pytest.approx(
                    cones.ray(2 * a, 4 * h)["slope_loss"], abs=1e-12
                )
