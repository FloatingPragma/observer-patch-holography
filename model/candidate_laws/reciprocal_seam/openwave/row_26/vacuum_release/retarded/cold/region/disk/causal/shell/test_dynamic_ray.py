"""Calibrations independent of the perturbed endpoint shooting formulas."""

import json
from math import atanh, exp, pi, sqrt, tan
import numpy as np
from scipy.integrate import quad
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell import (
    light as l,
)


def test_blank_and_closed_static_result():
    data = l.run()
    l.verify(data, json.loads((l.HERE / "light.json").read_text()))
    zero = data["blank"]
    np.testing.assert_allclose(zero["round_clock"], 4 * l.L, atol=2e-12, rtol=0)
    for leg in ("out_", "back_"):
        np.testing.assert_allclose(
            [zero[leg + k] for k in ("emitter", "receiver", "bend", "log_frequency")],
            [pi / 6, pi / 6, 0.0, 0.0],
            rtol=0,
            atol=2e-13,
        )
    ref = data["constant"]["kernel"]
    s = l.L / l.R
    np.testing.assert_allclose(ref["round_clock"], 8 * (atanh(s) - s), rtol=1e-13)
    np.testing.assert_allclose(ref["out_bend"], 4 * tan(l.ANGLE / 2) / l.R, rtol=1e-13)
    for k, static in ref.items():
        changing = data["moving"]["kernel"][k]
        assert abs(data["negative"]["kernel"][k] + changing) < 1e-12
        if "frequency" not in k:
            assert 0 < 0.4 * static < changing < 1.6 * static
    for trial in ("moving", "constant"):
        d = data[trial]

        def err(key):
            return max(abs(v - d[key][k]) for k, v in d["kernel"].items())

        assert err("fine") < err("coarse") / 12
        assert err("extrapolated") < 3e-9
    dynamic = data["moving"]["kernel"]
    assert abs(dynamic["out_emitter"] - dynamic["out_receiver"]) > 1e-4
    assert abs(2 * dynamic["out_clock"] - dynamic["round_clock"]) > 1e-4


def test_reverse_the_history():
    # Reflect time about the midpoint of the actual trip. Exact reversibility
    # exchanges the observer bearings and inverts the frequency ratio.
    eps = l.STEP
    T, forward = l.shoot(l.moving, 0.0, eps)

    def reverse(t):
        m, d = l.moving(T - t)
        return m, -d

    end, back = l.shoot(reverse, 0.0, eps)
    np.testing.assert_allclose(
        [end, back["clock"], back["emitter"], back["receiver"], back["log_frequency"]],
        [
            T,
            forward["clock"],
            forward["receiver"],
            forward["emitter"],
            -forward["log_frequency"],
        ],
        rtol=0,
        atol=2e-11,
    )


def test_neighbouring_pilot_marks():
    # Compare actual emission and reception intervals in each station's ticks.
    eps = l.STEP
    dt = 0.0005

    def elapsed(a, b):
        return quad(lambda t: sqrt(1 - 2 * eps * l.moving(t)[0] / l.R), a, b)[0]

    for start in (0.0, 2 * l.L):
        x, _ = l.shoot(l.moving, start - dt, eps)
        y, _ = l.shoot(l.moving, start + dt, eps)
        _, mid = l.shoot(l.moving, start, eps)
        ratio = elapsed(start - dt, start + dt) / elapsed(x, y)
        np.testing.assert_allclose(ratio, exp(mid["log_frequency"]), atol=1e-9, rtol=0)
