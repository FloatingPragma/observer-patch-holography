import json
from math import isclose, sqrt
import pytest
from . import null_shell as s


def test_two_shells_and_control():
    data = s.report()
    saved = json.loads(s.OUT.read_bytes())
    # asin in the two antiderivatives can round differently across platforms.
    for key in ("weighted_cubic_means", "rival"):
        assert data[key] == pytest.approx(saved[key], abs=2e-12, rel=0)
    for key in ("scope", "source_sha256", "pulses", "required_ratio_outer_over_inner"):
        assert data[key] == saved[key]
    z, w = data["weighted_cubic_means"]
    t = data["rival"]
    assert isclose(t["inner"], 1) and t["outer"] > 1 and t["release_r2_at_half"] < 0
    assert s.fit_shells(1.0, 1.0, z, w) == (1.0, 0.0)
    m, c = s.fit_shells(t["inner"], t["outer"], z, w)
    assert isclose(m, t["mu"]) and isclose(c, t["constant"])
    for row in data["pulses"]:
        x, y = row["required_eta_volume_changes"]
        assert isclose(y / x, data["required_ratio_outer_over_inner"])
        assert row["measured_shell_responses"] is None
        assert row["measured_null_area_slopes"] is None


def test_opposed_readings_with_flux():
    # The central profile fixes A=0 on this slice. One side can still mislead.
    r, target = 0.5, 0.03
    for gamma, tilt in ((1.0, 1.0), (1.25, 0.75)):
        for flux in (-1, 0, 1):
            for c in (0, -2 * gamma * flux / tilt):
                plus = 2 * gamma * tilt * flux + tilt**2 * c
                minus = -2 * gamma * tilt * flux + tilt**2 * c
                actual = target + r**3 * c / 2
                assert isclose(actual, target + r**3 * (plus + minus) / (4 * tilt**2))
                if c:
                    assert isclose(plus, 0, abs_tol=1e-13)
                    assert not isclose(actual, target)
                else:
                    assert plus + minus == 0 and actual == target


def test_weight_integral():
    for u, v in ((0.25, 0.375), (0.375, 0.5)):
        width, mean = s.moments(u, v)
        n = 2048
        y = 1 / sqrt(1 - u * u)
        q = sum((1 - (y + (j + 0.5) * width / n) ** -2) ** 1.5 for j in range(n)) / n
        assert abs(q - mean) < 1e-9


def test_ico_and_nonunique_pair():
    for mixed, radial, transverse in ((0, 0, 1), (0.75, 2, -4), (0, 0, 0)):

        def q(z):
            return 2 * mixed * z + z * z * radial + (1 - z * z) * transverse

        for y in (0.0, 1 / sqrt(5), -1 / sqrt(5)):
            ans = s.modes(q(1), q(-1), q(y), y)
            assert all(
                isclose(a, b, abs_tol=1e-12)
                for a, b in zip(ans, (radial, mixed, radial - transverse), strict=True)
            )
        if transverse == 1:
            assert q(1) == q(-1) == 0 and q(0) == 1
