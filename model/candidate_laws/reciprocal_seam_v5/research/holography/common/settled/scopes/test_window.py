"""Check both inverses, tilt, clock exposures and missing-launch control."""

import json
from fractions import Fraction as F
from math import exp, log, sqrt

import numpy as np

from ..journey.test_readings import assert_same
from ..sky import balls
from ..skyboost import filters
from . import views as v
from . import window as w


def test_exact_decoder():
    result = w.run()
    saved = json.loads((w.HERE / "receipt.json").read_text())
    eps = result.pop("chart_differences")
    saved.pop("chart_differences")
    assert_same(result, saved)
    assert eps["max_entry_error"] < 2e-6
    assert eps["max_without_time"] > 10
    assert result["gentle"]["sharp_bound"] == "41/9"
    assert result["OPH"]["sharp_bound"] == "17/8"
    for i, (key, k) in enumerate([("OPH", 1), ("gentle", 10)]):
        raw = result[key]
        assert sum(t is not None for t in raw["upper_tip_times"]) == k
        witness = [abs(F(y)) for y in raw["diagonal_witness"]]
        assert (max(witness) <= 1) == bool(i)
    times = result["gentle"]["upper_tip_times"]
    assert abs(times[1] - log(31) / 2) < 1e-14
    assert abs(times[-1] - log(55) / 2) < 1e-14


def test_replay_and_control():
    rec = v.run()
    assert_same(rec, json.loads((w.HERE / "views.json").read_text()))
    peak = rec["maxima"]
    assert peak["max_area_error"] < 0.002
    assert peak["static_equator"] > 1.28
    assert peak["gram_defect"] < 0.002
    null = rec["erased_launch"]
    z = 2 * null["positive"] / v.SIGNS - 1
    a, b = null["returns"]
    time = (b[0] - a[0]) / (2 * v.ARRIVALS)
    assert abs(z - null["post_mix_expected"]) < 0.0012
    assert abs(z - null["bright_expected"]) > 0.23
    assert abs(time - null["post_mix_clock_expected"]) < 0.005
    assert abs(time - null["bright_clock_expected"]) > 0.4


def test_tilt_and_coverage():
    for f, s in zip(filters.survey(True), filters.survey(False), strict=True):
        g, *w0 = map(float, f.normal)
        w0 = np.array(w0)
        setup = v.banks(f, s, v.R)
        for j in range(3):
            for sign in (1, -1):
                _, _, h = v.expose(setup, j, sign)
                assert min(h) > exp(-12)
        pole = w0 / np.linalg.norm(w0) if g > 1 else np.eye(3)[2]
        mat = v.R * (np.eye(3) + np.outer(w0, w0) / (1 + g))
        t = w0 * v.R / sqrt(1 - v.R**2)
        for n in [pole, *w.tangent(pole).T]:
            correct, project = v.compare(mat, t, n)
            assert abs(correct - 1) < 1e-12
            assert abs(project - (1 if n is pole else g)) < 1e-12
    # Independent Bernoulli and Poisson tails, including the control.
    assert (
        362 * exp(-v.SIGNS * 0.0012**2 / 2)
        + 244 * exp(-v.ARRIVALS * 0.005**2 / (2 * (12 + 0.005)))
        < 1e-6
    )


def test_equal_volume_slope_every_frame():
    for f, s in zip(filters.survey(True), filters.survey(False), strict=True):

        def survey(q, f=f, s=s):
            angle = balls.brentq(
                lambda t: balls.volume(q, t) - balls.volume(0.5, np.arcsin(v.R)),
                0.5,
                1.0,
            )
            radius = float(np.sin(angle))
            setup = v.banks(f, s, radius)
            exposed = [v.expose(setup, j, 1) for j in range(3)]
            x = np.stack([x for x, _, _ in exposed], axis=1)
            time = np.array([(h[0] - h[1]) / sum(h) for _, _, h in exposed])
            n = np.array([1.0, -2.0, 3.0]) / sqrt(14)
            correct, _ = v.compare(x, time, n)
            return q * v.R**2 * correct

        step = 1e-5
        dh = (survey(0.5 - step) - survey(0.5 + step)) / (2 * step)
        assert abs(dh + balls.weight(np.arcsin(v.R))) < 1e-8
