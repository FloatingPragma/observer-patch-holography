"""Check the measured moment projection and the conditional metric response."""

import json
from math import pi

import numpy as np
import pytest

from . import matched_boost as b


def test_measured_projection():
    fresh = b.report()
    saved = json.loads(b.OUT.read_bytes())
    assert fresh.keys() == saved.keys()
    for key, v in fresh.items():
        if key not in ("trials",):
            assert v == saved[key]
    a = fresh["A"]
    for n, panel in fresh["trials"].items():
        for d, archive in zip(panel, saved["trials"][n], strict=True):
            for k, v in d.items():
                if k != "cases":
                    np.testing.assert_allclose(v, archive[k], rtol=1e-10, atol=1e-12)
            s = d["squared_spatial_component"]
            for case, stored in zip(d["cases"], archive["cases"], strict=True):
                assert case == pytest.approx(stored, abs=1e-11)
                assert case["difference"] == pytest.approx(2 * s * a**5 / 3, abs=2e-12)
                assert case["area_per_coupling"] == pytest.approx(
                    -d["expected_entropy"] / (2 * pi), abs=1e-12
                )
                assert case["diamond_per_coupling"] == pytest.approx(
                    s * a**5 / 45, abs=1e-12
                )
                assert case["corrected"] == pytest.approx(
                    case["diamond_per_coupling"], abs=1e-12
                )
            assert abs(d["cases"][0]["equal_speed_diamond"]) < 1e-12
            assert (
                d["cases"][-1]["equal_speed_diamond"]
                > d["expected_diamond_per_coupling"]
            )
        assert panel[1]["expected_source"] / panel[0][
            "expected_source"
        ] == pytest.approx(16 / 9)


def test_unrestricted_improvement_and_mismatch():
    random = np.random.default_rng(13)
    for a, s, c, k in random.uniform(
        [0.1, 0.1, -3, 0.1], [1.1, 2.0, 3.0, 5.0], (50, 4)
    ):
        rho = -12 * a**3 * c
        p = a**5 * (1 / 3 + 2 * c)
        tensor = np.diag([rho, -p, p, 0])
        b0 = a**2 + random.uniform(-0.1, 0.1)
        frames = b.matched(s, b0)
        np.testing.assert_allclose(b.read(b.G, frames), -1.0, atol=1e-13)
        expected = 2 * s * a**5 / 3 + 4 * s * a**3 * c * (a**2 - b0)
        assert np.diff(b.read(tensor, frames))[0] == pytest.approx(expected, abs=2e-12)
        # Invert Einstein at matched tetrads first, then use the diamond formula.
        curvature = -k * np.trace(b.G @ tensor)
        ricci = k * tensor + curvature * b.G / 2
        h = (curvature * b.G + 6 * ricci) / 180
        np.testing.assert_allclose(h, k * b.volume_per_coupling(tensor), atol=1e-13)
        d = np.diff(b.read(h, frames))[0]
        fixed = [b.moving(1, 0), b.moving(1, s), b.moving(2, s)]
        assert d == pytest.approx(b.three_frames(*b.read(h, fixed), b0), abs=2e-13)
        np.testing.assert_allclose(d, k * expected / 30, atol=1e-12)
    with pytest.raises(ValueError):
        b.matched(1, 6)


def test_conditioning_needs_no_prior_on_improvement():
    # Use simultaneous reading errors and the measured mean to absorb a gain error.
    rng = np.random.default_rng(26)
    for _ in range(60):
        real = rng.normal(size=3)
        eps = 1e-5
        u = 1e-3
        bstar = 0.26
        bmeas = bstar + rng.uniform(-u, u)
        got = real + rng.uniform(-eps, eps, 3)
        mhat = np.mean(got[1:]) - got[0]
        budget = (2 + bmeas / 3) * eps + u * (abs(mhat) + 2 * eps) / 3
        assert abs(b.three_frames(*real, bstar) - b.three_frames(*got, bmeas)) <= budget
