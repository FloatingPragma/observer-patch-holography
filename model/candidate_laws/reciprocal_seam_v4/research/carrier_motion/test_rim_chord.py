"""Independent checks of the incidence law, units and controls."""

import json
from math import atanh, log, pi, sqrt

import pytest
from scipy.integrate import quad

from . import rim_chord as t
from . import rim_sphere as s


def test_two_readers_and_the_failed_location_control():
    deposited = json.loads((t.HERE / "rim_chord.json").read_bytes())
    observed = t.make()
    assert observed["source"] == deposited["source"]
    for team, saved in zip(observed["teams"], deposited["teams"], strict=True):
        lo, hi = team["area_bounds"]
        assert 48.45 < lo < 16 * pi < hi < 51.68
        assert team["area_bounds"] == pytest.approx(saved["area_bounds"], abs=1e-10)
        assert team["false_area_lower_if_equal_holder_weights"] > 62.7
        assert team["mean_log_count"] == pytest.approx(team["exterior_rate"] * log(3))
    with pytest.raises(ValueError):
        t.interval(0.3, 0, 1.0, 1.0, 1, 1)
    with pytest.raises(ValueError):
        t.interval(0.3, 0, 1.0, 0, 1, 0.4)


def test_chord_shortfall_by_direct_curved_lens_integration():
    # A right triangle gives T_K(L/2) = mu T_K(R) for each incident ray.
    from math import atan, atanh

    for k in (-0.1, 0.0, 0.1):
        r = s.radius(k)
        y, z = s.sc(k, r)
        w = sqrt(abs(k))

        def chord(mu, k=k, r=r, w=w, y=y, z=z):
            if k == 0:
                return 2 * mu * r
            angle = atanh if k < 0 else atan
            return 2 * angle(w * mu * y / z) / w

        # Min chord/(2 mu) is R for K>=0, T_K(R) otherwise.
        assert min(r, y / z) > t.RHO
        for d in (0.2, 1.0, 2.9):
            sn, cs = s.sc(k, d / 2)
            a = sn * z / (cs * y)
            tail = quad(lambda mu, d=d: 2 * mu * (1 - chord(mu) / d), 0, a)[0]
            p = s.fraction(k, r, d)
            assert p == pytest.approx(s.area(k, r) * d * (1 - tail) / (4 * s.V0))
            assert 0 < tail <= d**2 / (12 * t.RHO**2)
            lo, hi = t.interval(p, 0, d, 0, t.VOLUME, t.RHO)
            assert lo < s.area(k, r) < hi


def test_spheroids_agree_with_closed_surface_formula():
    for c in (1, 1.5, 1.9):
        for d in (0.3, 1.0, 1.8):
            row = t.spheroid(c, d)
            a = sqrt(8 / c)
            e = sqrt(1 - (c / a) ** 2)
            expected = 2 * pi * (a**2 + c**2 * atanh(e) / e)
            assert abs(row["area_from_short_chord_correction"] - expected) < 1e-9
            assert abs(row["area_from_transverse_integral"] - expected) < 1e-9
            assert row["ignoring_short_chords"] < expected
            assert row["only_polar_flights_even_after_correction"] > expected
