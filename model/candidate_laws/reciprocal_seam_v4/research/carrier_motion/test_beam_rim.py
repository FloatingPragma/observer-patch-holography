"""Independent ray shooting, fixed-areal volume, and false-return controls."""

import json
from math import exp, log, sin, sinh
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.optimize import brentq

from . import beam_rim as b

NODES, WT = [(x + shift) / 2 for x, shift in zip(leggauss(48), (1, 0), strict=True)]


def log_probability(r, z, A, B, d, t):
    """Integrate the static line element outwards from its optical turning radius."""

    def ray(s):
        # y = s + u²(r-s). Stable near a barely dipping chord.
        gap = (r - s) * NODES**2
        y = s + gap
        h = 1 - y * y
        lapse = np.sqrt(h) * np.exp(t * A * (b.c(b.HOME) - b.c(y)))
        F = h - 2 * t * (B + (A - B) * y * y) / y
        impact = s / (b.q(s) * exp(t * A * (b.c(b.HOME) - b.c(s))))
        deltaC = gap * (s * s + s * y + y * y - 1) / (s * (1 - s * s) * y * h)
        log_f_over_b = (
            np.log1p(gap / s)
            - 0.5 * np.log1p(-gap * (s + y) / (1 - s * s))
            + t * A * deltaC
        )
        weights = (
            WT
            * 2
            * (r - s)
            * NODES
            / (lapse * np.sqrt(F * (-np.expm1(-2 * log_f_over_b))))
        )
        return weights.sum(), weights @ (impact * (lapse / y) ** 2)

    s = brentq(lambda y: ray(y)[0] - z / (1 + t * d), r - 0.02, r - 1e-9, xtol=2e-16)
    return 2 * log(sin(ray(s)[1]))


def test_independent_shooting():
    for r in b.RIMS:
        for j in (1, 2, 3):
            z = j * b.Z
            np.testing.assert_allclose(
                log_probability(r, z, 0, 0, 0, 0),
                log(b.td.probabilities(r, b.Z)[j - 1]),
                rtol=0,
                atol=2e-10,
            )
            for A, B, d in ((0.43, -0.2, -0.02), (0.3, 0.3, 0.07), (0.15, -0.15, 0.2)):

                def difference(t, r=r, z=z, A=A, B=B, d=d):
                    return (
                        log_probability(r, z, A, B, d, t)
                        - log_probability(r, z, A, B, d, -t)
                    ) / (2 * t)

                numerical = (4 * difference(1e-4) - difference(2e-4)) / 3
                np.testing.assert_allclose(
                    numerical, b.log_slopes(r, A, B, d, 0)[j - 1], rtol=0, atol=5e-8
                )


def test_hidden_change_and_order():
    for r in b.RIMS:
        for j in (1, 2, 3):
            z = j * b.Z
            K = b.td.forecast(r, z) / b.td.probabilities(r, b.Z)[j - 1]
            np.testing.assert_allclose(
                b.column(r, z), K - 2 * b.c(r) * (z / np.tanh(z) - 1), atol=1e-14
            )
        a = 0.1
        np.testing.assert_allclose(
            b.log_slopes(r, a, -a, a * b.c(b.HOME), 2 * a * b.c(r)), 0, atol=5e-16
        )
    p, q = (b.gates(b.HOME) - b.gates(b.OUTER))[:, 0]
    assert q < p < 0
    assert b.volume(0.1, -0.1) < 0 < b.volume(-0.1, 0.1)


def test_selected_volume_and_fit():
    for a, y, d in (
        (0.43, -0.2, -0.02),
        (0.3, 0.3, 0.07),
        (0.15, -0.15, 0.2),
        (0.0, 0.0, 0.45),
    ):
        r = b.synthetic(a, y, d)
        np.testing.assert_allclose(r["solution_A_B_d"], [a, y, d], rtol=0, atol=1e-9)
        np.testing.assert_allclose(r["alternate_A_B"], [a, y], rtol=0, atol=1e-9)
        np.testing.assert_allclose(r["observed_minus_forecast"], 0, atol=2e-11)

        def v(t, a=a, y=y):
            return quad(
                lambda x: (
                    x * x / np.sqrt(1 - x * x - 2 * t * (y + (a - y) * x * x) / x)
                ),
                b.INNER,
                b.OUTER,
            )[0]

        slope = (v(1e-6) - v(-1e-6)) / 2e-6
        np.testing.assert_allclose(r["conditional_volume_over_4pi"], slope, atol=2e-10)
        np.testing.assert_allclose(r["volume_selection"]["selected"], slope, atol=2e-10)
    negative = b.selection(0.43, -0.2)
    assert negative["frozen"] > 0 > negative["selected"]


def test_guide_and_reference():
    data = b.receipt()
    stored = json.loads(Path(b.__file__).with_suffix(".json").read_text())
    assert stored["inputs"] == data["inputs"]
    translates = data["translated_source"]
    early, late = translates["arms"]
    np.testing.assert_allclose(
        np.array(late["measured_at_five_radii"])
        / np.array(early["measured_at_five_radii"]),
        17 / 15,
        atol=2e-11,
        rtol=0.0,
    )
    np.testing.assert_allclose(
        np.array(late["conditional_equal_eta_one"])
        / np.array(early["conditional_equal_eta_one"]),
        17 / 15,
        atol=2e-11,
        rtol=0.0,
    )
    for p in translates["conditional_blank_paths"].values():
        assert p["m_plus_abs_X"][0] > 0.54375
        assert p["m_minus_abs_X"][1] < 0.45625
    g = data["guide_control_only"]
    assert g["pulse_bound_D"][-1] < g["other_cone_D"][0]
    for r, scale in zip(b.RIMS, g["reenacted_blank_scales"], strict=True):
        np.testing.assert_allclose(
            scale * (np.sinh(b.Z * np.arange(1, 4)) / sinh(4 * b.Z)) ** 2,
            b.td.probabilities(r, b.Z),
            rtol=1e-14,
        )
    assert g["third_to_second_guide"] < 1 < g["third_to_second_geometry"]
    assert g["prompt"]["solution_A_B_d"] == [0, 0, 0]
    assert g["nearest_added"]["observed_minus_forecast"][2] > 0.068
    assert g["nearest_added"]["observed_minus_forecast"][0] < -0.0012
    design = data["conditional_design"]
    assert max(design["last_blank_radial"], design["last_blank_tag_and_reply"]) < 0.13
