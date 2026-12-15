"""Check the angular predictions on radial flights and drifting local units."""

import json
from math import atanh, exp, sqrt, tanh

from scipy.integrate import quad

from ...runner import check
from . import optical_rings as o


def test_held_rays_and_clocks():
    data = json.loads(o.OUT.read_bytes())
    check(o.report(), data)
    for band in data["bands"]:
        u, v = band["radii"]
        left, right = band["controls"]
        assert [s for s, _ in left["screen"]] == [s for s, _ in right["screen"]]
        assert abs(left["actual"]["radial"] - right["actual"]["radial"]) < 1e-14
        for name, margin in (("landing", 0.002), ("excess", 0.000075)):
            assert left["prediction"][name][0] > right["prediction"][name][1] + margin
        for arm in band["controls"]:
            assert arm["held_round"] < 0.263 and arm["outbound"] < 0.14
            # Independently integrate in areal radius, holding launch sine 1/3.
            b = u / (3 * sqrt(1 - u * u))

            def track(r):
                q = sqrt(1 - r * r)
                f = q / (
                    1
                    + arm["tilt"]
                    * (2 * (atanh(r) - atanh(u)) / (atanh(v) - atanh(u)) - 1)
                )
                s = b * q / r
                c = sqrt(1 - s * s)
                return s / (r * f * c), 1 / (f * q), s * s / (f * q * c * (1 + c))

            for j, name in enumerate(("landing", "radial", "excess")):
                value = quad(lambda x: track(x)[j], u, v)[0]
                assert abs(value - arm["actual"][name]) < 1e-13
                low, high = o.bounds(u, arm["screen"])[name]
                assert low < value < high


def test_cell_units_and_independent_null_rays():
    for u, v in o.BANDS:
        width = atanh(v) - atanh(u)
        qu = sqrt(1 - u * u)
        for tilt in (-0.2, 0.2):
            arm = o.controls(u, v, tilt)
            for j, (s, _) in enumerate(arm["screen"]):
                x = j * width / o.BINS
                r = tanh(x + atanh(u))
                q = sqrt(1 - r * r)
                f = q / (1 + tilt * (2 * x / width - 1))
                # Independent ring readings with varying cell and speed standards.
                cell = 0.0001 * exp(0.7 * (r - u))
                beta = exp(-0.3 * (r - u))
                period = cell * beta
                P = (q / period) / (qu / 0.0001)
                H = r / cell
                rho = H / (beta * P)
                R = rho * 0.0001 / qu
                assert abs(u / (2 * qu * s) - R) < 1e-9
                if j == o.BINS:
                    assert abs(H * 0.0001 / qu - R) > 0.001
                A = f * (1 - 0.7 * r)
                B = f * (-r * r / q**2 - 0.4 * r)
                h = A - B + 0.3 * f * r
                assert abs(h - f / q**2) < 1e-14
                if j < o.BINS:
                    sn, phi = arm["screen"][j + 1]
                    assert sn < s
                    assert phi > arm["screen"][j][1]
