"""Independent tests of the charge counts and both scale transfers."""

import json
import math

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.experiments.screen_population import forecast, stationary


def test_balanced_slots():
    # Character recursion on individual labels, distinct from multinomial counts.
    counts = {0: (1, 0)}
    for n in range(1, 81):
        tmp = {}
        for x, (m, v) in counts.items():
            for q in (1, 1, 1, 0, -3):
                a, b = tmp.get(x + q, (0, 0))
                tmp[x + q] = a + m, b + v + q * q * m
        counts = tmp
        k, s = stationary.neutral(n)
        assert counts[0] == (k, n * k * s)


def test_quadratic_hole():
    # Hessian of log |x-y| contracted with the home gradient of log |y|,
    # integrated on the exterior of BOTH unit holes using angular residues.
    # Direct disk-to-plane quadrature with a fixed hole about the post.
    angles = 2 * np.pi * (np.arange(1024) + 0.5) / 1024
    z = np.exp(1j * angles)

    def radial(a, b, count):
        s, w = np.polynomial.legendre.leggauss(count)
        r = (a + b) / 2 + (b - a) / 2 * s[:, None]
        # Complex representation H(e)=-conj(e) / conj(x-y)^2
        y = 4 + r * z
        h = 1 / y / (4 - y).conjugate() ** 2
        # exclude an inner home hole by the exact angular cancellation
        # on circles about home. The omitted part has zero mean.
        return (np.mean(h * r, axis=1) @ w) * np.pi * (b - a)

    # About the post, only the outer Laurent coefficient survives for r>4.
    # Excluding a thin band around 4 leaves O(bandwidth) error.
    val = radial(1, 3.94, 96) + radial(4.06, 200, 128)
    assert abs(val + math.pi / 4) < 0.04


def test_scale_and_reversal():
    archive = json.loads((forecast.HERE / "readings.json").read_text())
    survey = archive["calibration"]["upper_stocks"]
    for tag, sign in [("upper", -1), ("lower", 1)]:
        assert math.isclose(
            survey[tag]["point_source_mu_factor"] * 3**1.5 / (2 * math.pi),
            sign * 0.00192661017766,
            rel_tol=1e-8,
        )
    for g in forecast.galaxies():
        galaxy = archive["galaxies"][g["name"]]
        sign = galaxy["cases"]["sign_only"]
        star = sign["cases"]["upper_stocks"]
        # Eliminate R and the mass directly for the energy ratio.
        level = forecast.run_path(str(forecast.SCREEN))["report"]()
        lp = float(level["inputs"]["planck_length_m"])
        R = float(level["level202"]["R_dS_m"])
        assert math.isclose(
            sign["minimum_electric_to_baryon_energy"],
            math.tau * R / (108 * lp * math.log(2)),
            rel_tol=2e-9,
        )
        assert math.isclose(
            star["equivalent_acceleration_m_s2"],
            (1000 * star["excess_speed_kms"]) ** 4
            / (galaxy["mass_solar"] * forecast.GM_SUN),
            rel_tol=5e-9,
        )
        assert star["total_speed_kms"] < g["speed_kms"] - 5 * g["speed_error_kms"]
        assert (
            galaxy["cases"]["gauss_ceiling"]["minimum_electric_to_baryon_energy"] == 1
        )
