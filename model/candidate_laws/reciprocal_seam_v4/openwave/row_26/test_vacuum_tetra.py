"""Model space control from the ordinary cosine laws, without fitting any positions."""

import json
from mpmath import mp
import pytest

from . import vacuum_tetra as v


@pytest.mark.parametrize("k", [-1, 0, 1])
def test_linear_variation_and_scale(k):
    with mp.workdps(70):
        h = mp.mpf("1e-10")
        for r in map(mp.mpf, v.RADII):
            d, w, a, b = v.calibration(k, r)
            assert mp.mpf("1.74") < -a / r**4 < mp.mpf("1.81")
            assert abs(w - 4) < 0.01 and abs(b + 10) < 0.04
            assert abs(v.calibration(k, r, True)[3] / r + mp.mpf("12.4")) < 0.12
            for length in (False, True):
                for delta in (0, 1):

                    def data(t):
                        return v.simulate(k + t * delta, r, t, t / 10**6, length)

                    z0 = data(0)
                    plus = data(h)
                    minus = data(-h)
                    measured = v.contrast(
                        [(x - y) / (2 * h) for x, y in zip(plus, minus, strict=True)], w
                    )
                    expected = a * delta + v.calibration(k, r, length)[3] / 10**6
                    assert abs(measured - expected) < mp.mpf("1e-22")
                    assert abs(mp.det(v.gram(k, z0))) < mp.mpf("1e-56")
                    change = (mp.det(v.gram(k, plus)) - mp.det(v.gram(k, minus))) / (
                        2 * h
                    )
                    assert abs(
                        change
                        + 16 * v.sine(k, d) * measured / (27 * d * v.sine(k, r) ** 2)
                    ) < mp.mpf("1e-16")
            # A free multiplicative length calibration has the same effect as -2K.
            assert abs(
                v.contrast([2 * r * r] * 4 + [2 * d * d] * 6, w) + 2 * k * a
            ) < mp.mpf("1e-62")
            factor = mp.mpf("1.04")
            scaled = [factor**2 * x for x in v.simulate(k, r, h, 0)]
            assert abs(mp.det(v.gram(k / factor**2, scaled))) < mp.mpf("1e-56")


def test_finite_inverse_and_data():
    data = json.loads(v.OUT.read_bytes())
    with mp.workdps(60):
        for known, replay in zip(data["panels"], v.report()["panels"], strict=True):
            k = known["k"]
            for case, current in zip(
                known["controls"], replay["controls"], strict=True
            ):
                assert current["squared_ranges"] == case["squared_ranges"]
                z = [list(map(mp.mpf, row)) for row in case["squared_ranges"]]
                length = case["offset_unit"] == "length"
                dk, c, gain = v.linear(k, z, length)
                assert abs(float(dk) - case["delta_k"]) < 0.00000864
                assert 1e7 < gain < 1.66e7
                kh, ch = v.recover(k, z, length)
                assert abs(kh - k - mp.mpf(str(case["delta_k"]))) < mp.mpf("1e-27")
                assert abs(ch - mp.mpf(str(case["offset"]))) < mp.mpf("1e-30")
                assert abs(dk - case["linear_delta_k"]) < 1e-16
                assert abs(c - case["linear_offset"]) < 1e-19


@pytest.mark.parametrize("k", [-1, 0, 1])
def test_area_with_volume_held(k):
    with mp.workdps(50):
        r = mp.mpf(".04")

        def volume(a, x):
            if not a:
                return 4 * mp.pi * x**3 / 3
            return mp.pi * (2 * x - v.sine(a, 2 * x)) / a

        V = volume(k, r)

        def held(a):
            x = mp.findroot(lambda y: volume(a, y) - V, r)
            return 4 * mp.pi * v.sine(a, x) ** 2

        h = mp.mpf("1e-9")
        derivative = (held(k + h) - held(k - h)) / (2 * h)
        s = v.sine(k, r)
        expected = (
            (3 * V * mp.sqrt(1 - k * s * s) / s - 4 * mp.pi * s * s) / k
            if k
            else -4 * mp.pi * r**4 / 5
        )
        assert derivative < 0 and abs(derivative - expected) < mp.mpf("1e-27")
