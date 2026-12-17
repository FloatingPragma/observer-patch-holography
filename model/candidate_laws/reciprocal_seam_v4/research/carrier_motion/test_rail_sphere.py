"""Distinguish the optical and proper reconstructions and check a wrong bearing."""

import pytest
from mpmath import mp

from . import rail_sphere as s
from .rail_motion import read


def test_paired_controls():
    out = read("rail_sphere")
    assert s.make() == out
    a, b = out["controls"]
    assert a["all_patch_checks"] and not b["all_patch_checks"]
    assert a["outer_area"] == b["outer_area"]
    assert (
        b["volume"] / a["volume"] > 1.12
        and out["first_standard_difference_zero_based"] == 7
    )
    assert out["position"]["shell_from_centre"] == 3
    assert out["position"]["bearing"] == [2 / 7, -3 / 7, 6 / 7]


def test_independent_rescaling_and_failures():
    with mp.workdps(90):
        pilots, _, _, dt, mu = s.control()
        eps = mp.mpf("1e-45")
        h, g, geom, d = s.infer(pilots, dt, mu, 6, eps)
        h2, _, geom2, _ = s.infer(pilots, dt * 3, mu / 3, 6, eps)
        assert abs(h2 - 3 * h) < eps
        vol = s.measure(h, geom)[-1][2]
        assert abs(s.measure(h2, geom2)[-1][2] - 27 * vol) < eps
        with pytest.raises(ValueError, match="positive"):
            s.infer(pilots, dt, 0, 6, eps)
        with pytest.raises(ValueError, match="contrast"):
            s.infer(pilots | {"standard": pilots["monopole"]}, dt, mu, 6, eps)
        wrong = pilots["dipole"].copy()
        wrong[2] += mp.mpf("1e-10")
        with pytest.raises(ValueError):
            s.infer(pilots | {"dipole": wrong}, dt, mu, 6, eps)
        with pytest.raises(ValueError, match="unit"):
            s.locate(d, g, [pilots["monopole"]] + [pilots["dipole"]] * 3, eps)
        with pytest.raises(ValueError, match="single"):
            s.locate(d, g, [[0] * 6] * 4, eps)
