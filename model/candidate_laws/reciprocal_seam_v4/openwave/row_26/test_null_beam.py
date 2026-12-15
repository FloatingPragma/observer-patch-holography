"""Independent checks of the directional pulses, two-end readings and one mode."""

from itertools import product
import json
from math import exp, expm1, pi, sinh, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import null_beam as b, current_ball


@pytest.fixture(scope="module")
def receipt():
    now = b.report()

    def agree(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for key in x:
                agree(x[key], y[key])
        elif isinstance(x, list):
            for i, j in zip(x, y, strict=True):
                agree(i, j)
        elif isinstance(x, float):
            assert x == pytest.approx(y, rel=1e-8, abs=1e-11)
        else:
            assert x == y

    agree(now, json.loads(b.OUT.read_bytes()))
    return now


def test_null_profiles_with_unused_axes_and_off_grid_copies():
    config = json.loads(b.h.OUT.read_bytes())
    gain = np.array(config["gain_coefficients"])
    start = np.array(config["point"])
    h = 2 * b.GUIDE.ordered(b.GUIDE.tapes(4)).imag
    trial = np.random.default_rng(19)
    for i, n in product((1, 2), b.RESOLUTIONS):
        axis = np.array(config["flat_frame"][i][1:])
        for _ in range(4):
            p = start + trial.uniform(-0.042, 0.042, size=4)
            ell = gain @ (p - start) - axis @ p[1:]
            target = np.array([ell, (1 - ell**2) / 2, (1 + ell**2) / 2])
            got = b.displacement(gain, axis, h, n, p)
            np.testing.assert_allclose(got, target, rtol=0, atol=2e-12)
            raw = b.displacement(gain, axis, h, n, p, False)
            assert (raw * b.SIGN) @ raw == pytest.approx(
                -(gain[0] ** 2) / (3 * n * n), abs=2e-12
            )
            np.testing.assert_equal(
                b.displacement(gain, axis, h * 0, n, p), np.zeros(3)
            )
    with pytest.raises(ValueError):
        b.displacement(gain, axis, h, 512, np.array([0.9, 0, 0, 0]))


def test_rank_and_vacuum_reference(receipt):
    expected = b.GUIDE.theory(b.HORIZON)
    cfg = json.loads(b.h.OUT.read_bytes())
    k = np.array(cfg["gain_coefficients"])
    axis = np.array(cfg["flat_frame"][1][1:])
    for arm in receipt["arms"]:
        tips = np.array(arm["tips"])
        delta = tips[1] - tips[0]
        radius = arm["flat_radius"]
        assert -delta @ b.h.ETA @ delta == pytest.approx(4 * radius**2)
        ell = (tips - np.array(cfg["point"])) @ k - tips[:, 1:] @ axis
        left, r = ell
        z = (left + r) / 2
        x = np.array([left, z, r])
        K = -((x[:, None] - x) ** 2) / 2
        assert np.linalg.det(K) == pytest.approx(
            -(((left - z) * (left - r) * (z - r)) ** 2) / 4, rel=1e-9, abs=1e-19
        )
        vacuum = -1 / (16 * pi * pi * radius**2)
        assert K[0, -1] / vacuum == pytest.approx(60 * arm["conditional_entropy"])
        errors = []
        for p in arm["profiles"]:
            np.testing.assert_allclose(p["contrast"], K[::2, ::2], rtol=0, atol=1e-12)
            registered = b.vacuum(expected, p["sweeps_per_delay"], delta)[0]
            assert p["ordered_vacuum"] == pytest.approx(
                registered * arm["gain_product"], rel=1e-10
            )
            errors.append(abs(p["relative_error"]))
        assert errors[2] < 0.000066 and errors[2] < errors[1] < errors[0]
        # A common gain cancels. A changed gain on one arm does not.
        assert (2 * K[0, -1]) / (60 * 2 * vacuum) == pytest.approx(
            arm["conditional_entropy"]
        )
    ratio = ((sqrt(1 - b.RADIUS**2) + 0.6) / (sqrt(1 - b.RADIUS**2) - 0.6)) ** 2
    assert receipt["predicted_ratio"] == pytest.approx(ratio)
    assert receipt["one_mode_ratio"] == pytest.approx(ratio)


def test_finite_thermal_response_and_full_entropy(receipt):
    def integral(g):
        return quad(
            lambda x: 4 * pi * pi * x * g(x) / sinh(pi * x) ** 2, 0.25, 1, epsabs=1e-12
        )[0]

    total = integral(lambda x: 1)
    p0 = total / (total + integral(lambda x: 1 / expm1(2 * pi * x)))
    gradient = integral(lambda x: sqrt(1 + x * x)) / sqrt(3 * total)
    moment = integral(lambda x: x * sqrt(1 + x * x)) / sqrt(3 * total)
    # Independent full entropy using the earlier nested, clipped number words.
    count = current_ball.counts(8)
    for arm in receipt["arms"]:
        mode = arm["one_mode"]
        r, w = arm["flat_radius"], arm["flat_speed"]
        t = mode["strength"]
        u = sqrt((1 - w) / (1 + w))
        linear = r * r * u * gradient
        quadratic = linear * mode["centre_value"] + 1j * r**3 * u**2 * moment / 2
        assert abs(quadratic) ** 2 == pytest.approx(mode["quadratic_power"])

        # Recompute the displaced thermal probability by integrating the
        # coherent-state Gaussian mixture along the two quadratures.
        def prob(d):
            noise = sqrt(1 / p0 - 1)

            def side(a):
                return quad(
                    lambda z: exp(-z * z - (a + noise * z) ** 2) / sqrt(pi),
                    -10,
                    10,
                    epsabs=1e-14,
                )[0]

            return side(d.real) * side(d.imag)

        rates = [
            prob(0j),
            (prob(linear * sqrt(2 * t)) + prob(quadratic * sqrt(2 * t))) / 2,
            prob(quadratic * sqrt(t)),
        ]
        np.testing.assert_allclose(rates, mode["no_click"], rtol=1e-12)
        assert b.read_mode(*rates) == pytest.approx(2 * t * linear**2)
        assert mode["entropy_prediction"] == pytest.approx(arm["conditional_entropy"])
        assert abs(count["joint"] * r**4 * u**2 / arm["conditional_entropy"] - 1) < 1e-5


def test_detector_boundaries_and_controls():
    for q in (0, 0.04, 0.3):
        t = b.detector(0.08, 1.4, q)
        other = b.detector(0.08, 1.4, 0.0)
        assert t["contrast"] == pytest.approx(other["contrast"])
        assert t["quadratic_power"] >= other["quadratic_power"]
    assert b.read_mode(0.8, 0.8, 0.8) == 0
    with pytest.raises(ValueError):
        b.read_mode(0.8, 0.9, 0.8)
    with pytest.raises(ValueError):
        b.read_mode(0.8, 0.05, 0.8)
    with pytest.raises(ValueError):
        b.vacuum(np.ones(10), 32, np.ones(4))


def test_through_centre_cannot_detect_all_beams(receipt):
    # Weighted volume average over the flat rest ball. The azimuthal
    # integral of transverse y² is (1-z²)r²/2 at fixed longitudinal z.
    vals, weights = np.polynomial.legendre.leggauss(12)
    for arm in receipt["arms"]:
        ctrl = arm["control"]
        radius = arm["flat_radius"]
        d = arm["one_mode"]["centre_value"]
        lam = sqrt((1 - arm["flat_speed"]) / (1 + arm["flat_speed"]))
        e = ctrl["coefficient"]
        total, normal = 0.0, 0.0
        for i, w in zip(vals, weights, strict=True):
            r = (1 + i) * radius / 2
            factor = w * r * r * (radius**2 - r * r)
            for j, u in zip(vals, weights, strict=True):
                total += (
                    factor
                    * u
                    * (1 + e**2 * (d - lam * r * j) ** 2 * r**2 * (1 - j * j) / 2)
                )
                normal += factor * u
        assert total / normal == pytest.approx(ctrl["true_entropy_ratio"], abs=1e-12)
        assert total / normal > 1.0006
        raw = np.array(arm["side_readings"])
        np.testing.assert_allclose(raw, -((lam * radius / 2) ** 2) / 2, atol=2e-12)
        assert np.ptp(ctrl["side_K_ratios"]) == pytest.approx(
            ctrl["required_side_difference"]
        )
        assert np.ptp(ctrl["side_K_ratios"]) > 0.059
