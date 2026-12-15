"""Synthetic angle sums, independent shell volumes, and two invisible changes."""

from math import cos, exp, pi, sin, sqrt
import json
import pytest
from scipy.integrate import quad

from . import spatial_band as s


def test_replay_and_finite_sums():
    saved = json.loads(s.OUT.read_bytes())
    now = s.report()
    assert now["observed_track"] is saved["observed_track"] is None
    assert saved["bins"] == s.BINS and saved["synthetic_step"] == s.STEP
    for row, known in zip(now["examples"], saved["examples"], strict=True):
        for key, item in row.items():
            assert item == pytest.approx(known[key], abs=1e-8, rel=0)
        u, v = row["band"]

        def exact(t):
            return quad(lambda r: 1 / (r * sqrt(1 - r * r - 2 * t / r)), u, v)[0]

        lo, hi = row["finite_interval"]
        secant = (exact(s.STEP) - exact(-s.STEP)) / (2 * s.STEP)
        assert 0.6 < lo < secant < hi < 1.15
        assert (
            abs(secant - row["gain"])
            < 15 * (v - u) * s.STEP**2 / (6 * u**4 * 0.74**3.5)
            < 0.0005
        )
        for x in row["computed_derivatives"]:
            assert abs(x - row["gain"]) < 1e-8
    with pytest.raises(ValueError):
        s.bracket((1, lambda x: 3 - x))


def test_nonconstant_metric():
    for u, v in s.ray.BANDS:
        for t in (-0.03, 0.03):
            # Static lapse with separate warp in F from angular_release.metric.
            ref = quad(
                lambda r: exp(-0.7 * t * cos(6 * r)) / (r * sqrt(1 - r * r)), u, v
            )[0]
            for angle in (0.5, 1 / 3):
                assert abs(s.integral(s.track(u, v, angle, t, "wave")) - ref) < 1e-11


def test_anchored_conformal_change():
    u, v = 0.25, 0.5

    def q(r):
        return sqrt(1 - r * r)

    def psi(r):
        return sin(pi * (r - u) / (v - u)) ** 4

    def change(r):
        w = pi * (r - u) / (v - u)
        d = 4 * sin(w) ** 3 * cos(w) * pi / (v - u)
        return -r * r * q(r) ** 2 * d - r**3 * psi(r)

    def integrate(fn):
        return quad(fn, u, v)[0]

    def dv(r):
        return 4 * pi * r * change(r) / q(r) ** 3

    assert abs(integrate(lambda r: dv(r) / (4 * pi * r**3))) < 1e-13
    volume = integrate(dv)
    assert volume > 0.2
    assert abs(volume - integrate(lambda r: 12 * pi * r * r * psi(r) / q(r))) < 1e-13
    # Movement changed but angular spatial moment unchanged when the lapse alone varies.
    assert integrate(lambda r: q(r) ** 2 / (1 - 2 * r * r) ** 1.5) > 0.2
