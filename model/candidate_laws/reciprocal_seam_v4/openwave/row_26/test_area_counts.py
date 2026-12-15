"""Independent count laws, correlated survey controls and the continuum target."""

import json
from pathlib import Path
from math import exp, log, pi, sinh

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_laguerre

from . import area_counts as a
from . import current_ball as ball


def probabilities(n, stop, power=0.0):
    # Geometric photon law after a displacement of squared modulus power.
    k = np.arange(stop)
    p = (n / (1 + n)) ** k / (1 + n) * exp(-power / (1 + n))
    p *= eval_laguerre(k, -power / (n * (1 + n)))
    tail = (n / (1 + n)) ** stop if power == 0 else 1 - p.sum()
    return np.r_[p, tail]


@pytest.mark.parametrize("n,stop", [(3.5, 1), (0.02, 4), (0.6, 8), (39, 979)])
def test_last_bin(n, stop):
    p = probabilities(n, stop)
    j = np.arange(stop + 1)
    dp = p * (j - n) / (n * (1 + n))
    dp[-1] = stop * (n / (1 + n)) ** stop / (n * (1 + n))
    levels = np.cos(3 * j) + j**2 / 100
    assert a.area_change(n, levels) == pytest.approx(dp @ levels, abs=1e-12)
    assert a.area_change(n, np.ones_like(j)) == 0
    h = -np.log(p)
    assert a.area_change(n, h) == pytest.approx(ball.entropy_weight(n, stop), abs=1e-12)
    assert h[-1] - h[-2] == pytest.approx(-log(n), abs=2e-13)


def test_displaced_two_modes():
    # Correlated and asymmetric survey. Both arms are mixtures of products.
    n, stop = 0.73, 5
    r = np.arange(stop + 1)
    survey = np.sin(r[:, None] ** 2 + 2 * r[None, :]) + r[:, None] / 4
    p = probabilities(n, stop)
    f, g, h = np.array([0.2, 0.91]), np.array([0.4, 0.17]), np.array([0.81, 0.17])
    s, d = f + g - h
    left = a.area_change(n, survey @ p)
    right = a.area_change(n, p @ survey)
    assert s < 0 < s + d
    assert abs((s - d) * (left - right) / 2) > 0.01

    def observed(t):
        def pair(power):
            return (
                probabilities(n, stop, t * power[0])
                @ survey
                @ probabilities(n, stop, t * power[1])
            )

        return (pair(2 * f) + pair(2 * g)) / 2 - pair(h)

    t = 1e-4
    slope = (4 * observed(t / 2) - observed(t)) / t
    assert slope == pytest.approx(s * left + d * right, abs=2e-9)
    assert abs(slope - (s + d) * (left + right) / 2) > 0.01


def test_calibrated_views_and_refinement():
    data = a.report()
    saved = json.loads(Path(a.__file__).with_suffix(".json").read_text())
    assert saved["source_sha256"] == data["source_sha256"]
    for v, b in zip(data["views"], json.loads(a.BEAM.read_text())["arms"], strict=True):
        assert v["required_eta_area_slope"] == pytest.approx(
            -b["conditional_entropy"], rel=1e-13
        )
        assert v["count_slope"] * a.COST == pytest.approx(
            b["conditional_entropy"], rel=1e-13
        )
    err = 1
    for j in (4, 6, 8):
        row = data["per_unit_R4_lambda2"][str(j)]
        assert row["entropy"] == pytest.approx(ball.counts(j)["joint"], rel=1e-13)
        assert row["one_bit_loss_residual"] > 4
        assert row["required_mean_loss"] == pytest.approx(
            a.aperture(j, 24)["required_mean_loss"], rel=1e-13
        )
        diff = abs(row["required_mean_loss"] - a.COST)
        assert diff < err
        err = diff
    assert err < 0.00014


def test_matched_binary():
    m = a.matched_count.continuum()
    bit = a.click_test()
    p = bit["reference_click_probability"]
    required = bit["gap_empty_minus_click_nats"]
    floor = bit["reference_nonnegative_mean_floor"]
    assert (1 - p) * required == pytest.approx(floor)
    # The calibration transfers to every frame including the moving pair.
    for v in a.matched_count.report()["views"]:
        assert required * v["click_slope"] == pytest.approx(
            v["calibrated_score"], rel=1e-13
        )
    assert m["click_slope"] * required == pytest.approx(ball.LIMIT, rel=1e-13)
    # Survey with the same blank gap but changing conditional mean.
    leakage = -0.1
    conditional_shift = (1 - p) * leakage
    assert abs(ball.LIMIT + conditional_shift - required * m["click_slope"]) > 0.08


def test_independent_continuum():
    def count(x):
        return 8 * pi**2 * x**3 / sinh(pi * x) ** 2

    assert quad(count, 0, 20)[0] == pytest.approx(a.COUNT, rel=1e-12)
    assert quad(lambda x: 2 * pi * x * count(x), 0, 20)[0] == pytest.approx(
        ball.LIMIT, rel=1e-12
    )
    assert log(36) < a.COST < log(37)
