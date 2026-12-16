"""Aperture averaging, short flights and the two-response comparison."""

import json
from math import sqrt

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from . import front_average as f


def test_unpooled_records_and_weight_control():
    data = f.report()
    old = json.loads(f.OUT.read_text())
    for new, saved in zip(data["probes"], old["probes"], strict=True):
        assert new["sphere"] == pytest.approx(saved["sphere"], abs=1e-10)
        assert abs(new["sphere"] - new["clock"]) < 1e-14
        assert abs(new["sphere"] - new["equal_polar_angles"]) > 0.009
        direct = f.tail.response(f.N, f.WIDTH, f.LAG // 2, shared=new["colour"] == 2)
        assert new["slopes"][1] * f.LATE == pytest.approx(
            direct["tail_slope"], abs=1e-12
        )
    with pytest.raises(ValueError):
        f.probe(1, False)


def test_flights_in_fixed_coordinates():
    # Integrate the exact spatially isotropic vacuum ray from the same fixed emitter.
    def last(t):
        def rate(x, m):
            u = t * m / (2 * x)
            return (1 + u) ** 3 / (1 - u)

        centre = f.START + f.DISTANCE
        s = solve_ivp(
            rate,
            [f.START, centre + f.R],
            [f.EARLY],
            method="DOP853",
            max_step=1 / 80,
            rtol=1e-13,
            atol=1e-14,
            t_eval=[centre, centre + f.R],
        )
        return np.diff(s.y[0])[0]

    h = 2e-6
    assert (last(h) - last(-h)) / (2 * h) == pytest.approx(
        f.imposed()["radial_difference_per_mass"], abs=1e-9
    )


def test_average_for_arbitrary_correlated_waves():
    rng = np.random.default_rng(420)
    n = 13
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    y = np.array([0.2, 0.01, -0.03])
    s = 0.55 - v @ y
    omega = np.arange(1, n + 1) * 3
    # Arbitrary correlations can change the coefficient at each receiver direction.
    c = rng.normal(size=(n, n)) @ rng.normal(size=n)
    x, w = np.polynomial.legendre.leggauss(32)
    phi = 2 * np.pi * np.arange(80) / 80
    root = np.sqrt(1 - x[:, None] ** 2)
    sphere = np.stack(
        np.broadcast_arrays(root * np.sin(phi), root * np.cos(phi), x[:, None]), axis=-1
    )
    for radius in [0.03, 0.14]:
        sky = np.cos((s - radius * (sphere @ v.T)) * omega) @ c
        time = np.cos((s + radius * x[:, None]) * omega) @ c
        assert w @ sky.mean(axis=1) == pytest.approx(w @ time, abs=3e-12)


def test_inverse_with_independent_volume_and_chords():
    out = f.imposed()
    for a, b in [(1, 1), (0.5, 1), (-1, 1), (1, 0)]:
        u, v = f.U, f.V

        def volume(e):
            def density(r):
                mass = b + (a - b) * r * r
                return r**2 / sqrt(1 - r * r - 2 * e * mass / r)

            return quad(density, u, v)[0]

        h = 2e-6
        avg = (
            (volume(h) - volume(-h))
            / (2 * h)
            / (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u))
        )
        response = f.flight.light()
        loc = np.array(response["reference"])
        cost = 0
        for i, p in enumerate(loc[:4]):
            for j, q in enumerate(loc[4:]):

                def factor(t):
                    m, x, y, z = (1 - t) * p + t * q
                    return m / sqrt(x * x + y * y + z * z)

                cost += (
                    f.flight.WEIGHTS[i, j]
                    * 2
                    * (a + b)
                    * (p[0] - q[0]) ** 2
                    * quad(factor, 0, 1)[0]
                )
        arrival = cost / (2 * (loc[3, 0] - loc[7, 0]) * loc[3, 0])
        np.testing.assert_allclose(
            f.inferred(arrival / out["clock_contrast_per_mass"], avg), [a, b], atol=3e-9
        )
    assert out["forecasts"][-1]["arrival_times_eta"] / out["forecasts"][-2][
        "arrival_times_eta"
    ] == pytest.approx(17 / 15)
