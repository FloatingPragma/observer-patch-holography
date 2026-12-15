"""Independent metric projection, wave jets, velocity-clock comparison and controls."""

import json

import numpy as np
import sympy as s

from . import sky_pressure as sky


def test_local_tensor():
    # P,V,C,U and the metric perturbation are divided by 2π here.
    r, u, v, z, n, mix, P, W = s.symbols("r u v z n mix P W")
    h = 1 - r**2
    A, B = u + r * v, r * z
    a, b = A**2 + B**2, 2 * A * B
    C = a + r * b
    Wt = 2 * a + (1 + r**2) * b / r

    def T(f):
        return (
            f.diff(u) * (A + z)
            + f.diff(v) * (2 * v + r * n + mix)
            + f.diff(z) * (2 * z + r * mix + n + 2 * v / r)
            + f.diff(P) * (P + a + b / r)
            + f.diff(W) * Wt
        )

    def R(f):
        return (
            f.diff(u) * v
            + f.diff(v) * n
            + f.diff(z) * mix
            + f.diff(P) * (a - P) / r
            + f.diff(W) * (C - W) / r
            + f.diff(r)
        )

    V = (P - W) / r
    S = P + u**2 / 3
    L = 4 * S + 2 * (C - u**2) / r**2
    time = L - 2 * r * V - 2 * r * r * T(S)
    mix = -V - r * r * R(S) - r * T(S)
    mass = r / 2 * (-2 * r * h * h * R(S) + 2 * r * h * mix + r * r * time)
    assert s.cancel(mass - r * (W - u * u - 2 * r * u * (v + r * z) / 3)) == 0
    local = (v**2 + z**2) / 2 + u * v / r
    release = (
        r
        * r
        * (T(mix) + r * T(time) / (2 * h) - R(time) / 2 + 2 * mass / h - r * time / h)
    )
    rho = z * z / 2 + v * v / 6 - u * (n + 2 * v / r) / 3
    j = (2 * v * z - u * mix) / 3
    p = v * v / 2 + z * z / 6 - u * n / 3
    assert (
        s.cancel(
            (R(mass) + r * T(mass) / h) / (2 * r * r)
            - (rho + 2 * r * j + r * r * p) / h
        )
        == 0
    )
    assert (
        s.cancel(T(mass) / (2 * r * r * h) - (r * rho + (1 + r * r) * j + r * p) / h)
        == 0
    )
    assert (
        s.cancel(
            (release - mass) / (2 * r**3)
            + h / r * (R(local) - v * z)
            - (r * r * rho + 2 * r * j + p) / h
        )
        == 0
    )
    # A free lapse with the compensating shift moves neither mass nor volume.
    f, ft, fr = s.symbols("f ft fr")
    assert s.cancel(2 * r * h * (-r * f) + r * r * 2 * h * f) == 0
    assert (
        s.cancel(
            -r * ft
            + r * (2 * h * ft) / (2 * h)
            - (h * fr - 2 * r * f)
            - 2 * r * f
            + h * fr
        )
        == 0
    )


def test_records_and_density():
    old = json.loads(sky.OUT.read_bytes())
    assert old["sweeps_per_unit"] == sky.GRID and old["density_half_step"] == 1e-6
    for case in old["cases"]:
        profile = sky.sky_volume.Profile(sky.GRID, case["width"])
        for point in case["points"]:
            m, r = point["m"], point["r"]
            result = sky.comparison(profile, m, r)
            np.testing.assert_allclose(
                list(result.values()), [point[k] for k in result], atol=1e-4, rtol=2e-8
            )
            assert abs(result["flux"] - result["flux_from_density"]) < 0.0003
            assert abs(result["volume_only"] - result["release_target"]) > 7000
            if m == 0.5:
                assert abs(result["local_only"] - result["release_target"]) < 1e-4
            else:
                assert abs(result["local_only"] - result["release_target"]) > 50
            dr = 2e-7
            left, right = [
                sky.comparison(profile, m, r + ds)["correction"] for ds in (-dr, dr)
            ]
            corrected = result["volume_only"] - r * r * (1 - r * r) * (right - left) / (
                2 * dr
            )
            assert abs(corrected - result["release_target"]) < 0.02
        control = sky.comparison(profile, 0.5, 0.25)
        assert abs(control["correction"]) < 1e-8
        assert abs(control["release_target"] - control["mass"]) < 1e-8


def test_areal_connection():
    """Differentiate the metric directly in log m, r, without the residual identity."""
    from math import atanh, exp, pi, sqrt

    for case in json.loads(sky.OUT.read_bytes())["cases"]:
        profile = sky.sky_volume.Profile(sky.GRID, case["width"])

        def metric(m, r):
            P, V, C, U = profile.radial(m * sqrt(1 - r * r), atanh(r))
            u, v, z, _, _ = sky.data(profile, m, m * r)
            left, right = (u + r * v), r * z
            a, b = left * left + right * right, 2 * left * right
            L = 4 * (P + U / 3) + 2 * (C - U) / r**2
            Br = (2 * pi * a - P) / r + 4 * pi * u * v / 3
            Bt = P + 2 * pi * (a + b / r) + 4 * pi * u * (left + z) / 3
            return np.array(
                [L - 2 * r * V - 2 * r * r * Bt, -V - r * r * Br - r * Bt, -2 * r * Br]
            )

        for point in case["points"]:
            m, r = point["m"], point["r"]
            h = 1 - r * r
            a, c, d = metric(m, r)
            mass = r / 2 * (h * h * d + 2 * r * h * c + r * r * a)
            dt = 2e-7
            at, ct, _ = (metric(m * exp(dt), r) - metric(m * exp(-dt), r)) / (2 * dt)
            ar = (metric(m, r + dt)[0] - metric(m, r - dt)[0]) / (2 * dt)
            release = (
                r * r * (ct + r * at / (2 * h) - ar / 2 + 2 * mass / h - r * a / h)
            )
            assert abs(mass - point["mass"]) < 1e-6
            assert abs(release - point["volume_only"]) < 0.02


def test_quiet_cavity_and_absolute_areas():
    from math import pi, sqrt

    # Independently labelled arms supply the expectation of each quadratic score.
    def menu(side):
        result = np.zeros(5)
        for label, count in ((-1, 2), (2, 1)):
            f = sky.sky_volume.Profile(sky.GRID, 1 / 160, side * label / 32)
            assert f.hi < 0.5 - 1 / 64 or f.lo > 0.5 + 1 / 64
            J, K = sky.moments(f, 0.5, 1 / 64)
            moments = [pi * f.integral(0, 1, k) for k in range(3)]
            result += count * np.array([*moments, K, J]) / 3
            for R in (0.25, 0.5):
                q = sqrt(1 - R * R)
                assert 0.5 * (1 - R) / q < f.lo < f.hi < 0.5 * (1 + R) / q
                target = moments[1] / q - moments[2] - moments[0] / 4
                assert abs(sky.sky_volume.ball(f, 0.5, R)["both"] - target) < 1e-8
        return result

    one, two = menu(1), menu(-1)
    np.testing.assert_allclose(one[:-1], two[:-1], rtol=0, atol=1e-8)
    assert abs(one[-1] + two[-1]) < 1e-8 and -281.26 < one[-1] < -281.25
    energy, second = one[1], one[2] + one[0] / 4
    matrix = np.array(
        [[energy - sqrt(1 - R * R) * second, energy] for R in (0.25, 0.5)]
    )
    assert abs(np.linalg.det(matrix)) > 1
