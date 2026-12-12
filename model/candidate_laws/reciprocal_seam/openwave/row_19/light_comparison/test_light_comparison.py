"""Independent checks on projection, moment bounds and positive/negative controls."""

import json
from math import exp, isclose, pi, sin, sqrt
from random import Random
from runpy import run_path
from pathlib import Path
from types import SimpleNamespace

from scipy.integrate import quad
from scipy.optimize import minimize
import pytest

m = SimpleNamespace(**run_path(str(Path(__file__).with_name("measure.py"))))
record = json.loads((m.HERE / "results.json").read_text())


def test_receipt_and_thermal_control():
    assert m.rounded(m.run()) == record
    assert record["release"] == "20261203-electric-seams-v1"
    for row in record["stacks"]:
        models = row["models"]
        low = row["two_error_floor_kms"]
        assert models["baryons"]["mean_kms"][1] < models["guard_ceiling"]["mean_kms"][0]
        assert models["guard_ceiling"]["mass_shift_pm_0.1dex_kms"][1] < low
        assert abs(row["measured_mean_kms"] - row["mean_from_table1_kms"]) < 0.05
    last = record["stacks"][-1]
    assert (
        4.07
        < last["models"]["horizon_ratio_exponential"]["shortfall_in_stat_errors"]
        < 4.08
    )
    assert 3.40 < last["models"]["horizon_ratio"]["shortfall_in_stat_errors"] < 3.41
    assert 3.20 < last["models"]["rotation"]["shortfall_in_stat_errors"] < 3.22
    assert (
        last["models"]["rotation"]["mass_shift_and_bootstrap_kms"][1]
        > last["measured_mean_kms"]
    )


def test_raw_digests_and_domain_fail_closed():
    with pytest.raises(ValueError):
        m.read(m.DATA, "0" * 64)
    with pytest.raises(ValueError):
        m.coefficients(10.0, 8.5e-11, True, 1.0, 2.0)


def test_shear_deprojection():
    # K=R=G=1 in the anomalous component. Integrate the excess surface
    # density from the shell projection of M(r)=r exp(-z/r²).
    def integrate(f):
        return quad(f, 0.0, pi / 2, epsabs=1e-12)[0]

    for z in (0.0, 0.001, 0.1, 0.42**2):

        def shear(radius):
            def angular(theta):
                q = z * (sin(theta) / radius) ** 2
                return exp(-q) * (1 - 2 * q)

            return integrate(angular) / (2 * pi * radius)

        reconstructed = 4 * integrate(lambda theta: shear(1 / sin(theta)))
        assert isclose(reconstructed, exp(-z), rel_tol=1e-11)
        if z:
            # Multiplying the unsuppressed shear by the local survival
            # factor fails because the ray intersects larger shells.
            wrong = integrate(lambda theta: sin(theta) * exp(-z * sin(theta) ** 2))
            assert wrong > reconstructed + 1e-4
        else:
            assert isclose(shear(1.0), 0.25)
    assert isclose(4 * integrate(lambda theta: sin(theta) ** 2 / pi), 1.0)


def test_planted_mixtures():
    rng = Random(132)
    a = record["accelerations_m_s2"]["horizon_ratio"]
    for screened in (True, False):
        for _ in range(200):
            r = rng.choice(record["radius_kpc"])
            masses = [10 ** rng.uniform(0.1, 0.6) for _ in range(9)]
            w = [rng.random() for _ in masses]
            x = sqrt(sum(v * sqrt(t) for v, t in zip(w, masses)) / sum(w))

            def raw(t):
                b = sqrt(m.GM * m.ACC * a * t)
                g = m.GM * t / r
                return g + b * (exp(-((g / b) ** 2)) if screened else 1.0)

            speed = sqrt(sum(v * raw(t) for v, t in zip(w, masses)) / sum(w))
            left, right = 10**0.05, 10**0.30
            lower, upper = m.coefficients(r, a, screened, left, right)
            assert (
                m.value_slope(lower, False, x)[0]
                <= speed
                <= m.value_slope(upper, True, x)[0]
            )


def test_extrema_with_independent_optimizer():
    # Optimize the actual endpoint mixtures in each radial bin. The
    # constrained optimizer uses neither the chord code nor its gradients.
    radii = record["radius_kpc"]
    j = 3
    stat = [
        row["velocity_stat_sys"][j][1]
        for row in json.loads(m.DATA.read_text())["rows"][2:]
    ]
    w = m.weights(stat)
    left, right = 10 ** (0.1 / 4), 10 ** (0.5 / 4)
    a = record["accelerations_m_s2"]["horizon_ratio"]
    for screened in (True, False):
        bounds = m.predict(a, screened, j, radii, w, [w])["mean_kms"]
        for upper in (False, True):
            x0 = 10 ** ((0.29 + (0.005 if upper else -0.005)) / 4)

            def objective(x):
                total = 0.0
                for xi, r, wi in zip(x, radii, w):

                    def y(t):
                        ordinary = m.GM * t * t / r
                        anomalous = sqrt(m.GM * m.ACC * a) * t
                        return ordinary + anomalous * (
                            exp(-((ordinary / anomalous) ** 2)) if screened else 1.0
                        )

                    p = (xi**2 - left**2) / (right**2 - left**2)
                    v2 = (
                        ((1 - p) * y(left * left) + p * y(right * right))
                        if upper
                        else y(xi * xi)
                    )
                    total += wi * sqrt(v2)
                return (-total if upper else total) / 200.0

            opt = minimize(
                objective,
                [x0] * 6,
                method="SLSQP",
                jac="3-point",
                bounds=[(left, right)] * 6,
                constraints={
                    "type": "eq",
                    "jac": lambda z: w,
                    "fun": lambda z: sum(a * b for a, b in zip(w, z)) - x0,
                },
                options={"ftol": 1e-11, "maxiter": 200},
            )
            assert opt.success
            value = 200.0 * opt.fun
            if upper:
                assert abs(bounds[1] + value) < 1e-7
            elif screened:
                assert bounds[0] <= value < bounds[0] + 1.0
            else:
                assert abs(bounds[0] - value) < 1e-7


def test_required_envelope_is_a_threshold():
    radii = record["radius_kpc"]
    inputs = json.loads(m.DATA.read_text())["rows"][2:]
    for j, stack in enumerate(record["stacks"]):
        stat = [row["velocity_stat_sys"][j][1] for row in inputs]
        w = m.weights(stat)
        box = [
            m.weights([s + e for s, e in zip(stat, errors)])
            for errors in m.product((-0.005, 0.005), repeat=6)
        ]
        target = stack["two_error_floor_kms"]
        for dex, a in stack["necessary_envelope_m_s2_by_mass_shift_dex"].items():
            below, above = [
                m.predict(a * z, False, j, radii, w, box, float(dex))["mean_kms"][1]
                for z in (0.99999, 1.00001)
            ]
            assert below < target < above
