"""The same measured source cannot use all proposed geometric readings."""

from fractions import Fraction as F
import json

import numpy as np

from . import gain_stress as m
from .history_check import compare
from .test_contact_clock import native


def test_replay_and_separate_signs():
    data = json.loads(m.OUT.read_bytes())
    fields = tuple(data["comparisons"]["fixed_tangent"])
    compare(m.read(), data, fields)
    # Direct repeat on each active pair, not the first-reply replacement.
    arms, _ = m.g.prepare()
    others, _ = m.sb.trials()
    arms.update({k: others[k] for k in ["X", "Y"]})
    layers = native()
    repeat = m.g.f.st.src.repeat_effect(False)
    for name in ("reference", "coherent", "same", "X", "Y", "high", "21/20"):
        rho = arms[name]
        oi = []
        for j in (0, 2):
            local = m.g.f.st.src.o.region(rho, j, 2)
            oi.append(3 - 4 * np.vdot(repeat, local).real)
        signs, e, s = m.g.s.predict(*oi)
        result = m.inspect(rho, layers)
        for axis in result["signs"]:
            np.testing.assert_allclose(axis, signs, rtol=0, atol=1e-13)
        np.testing.assert_allclose(result["energy"], e, rtol=0, atol=1e-13)
        np.testing.assert_allclose(
            result["pressure"], s.mean(axis=0), rtol=0, atol=1e-13
        )
    for row in data["comparisons"].values():
        e, s = (row[k][2] for k in ["energy", "pressure"])
        assert abs(4 * row["shape"] - e + 3 * s) <= 4
        assert abs(4 * row["volume"] + 3 * (e + 3 * s)) <= 8
        assert abs(4 * row["area"] + 3 * (e + s)) <= 6


def test_moments_and_signs():
    rows = json.loads(m.OUT.read_bytes())["comparisons"]
    fixed = rows["fixed_tangent"]
    psi = rows["psi"]
    assert fixed["volume"] == 0
    assert fixed["shape"] == 2 * m.UNIT
    assert fixed["energy"][2] == 4 * m.UNIT
    assert sum(fixed["energy"]) < 0
    for key, moments, means in [
        ("psi", (4, 28, 68), (16, 16)),
        ("fixed_tangent", (24, 96, 56), (48, -16)),
    ]:
        assert rows[key]["rest"] == [x * m.UNIT for x in moments]
        assert rows[key]["shell_means"] == [x * m.UNIT for x in means]
    assert np.all(np.array(fixed["rest"]) <= 6 * np.array(psi["rest"]))
    x, y, xy = (rows[key] for key in ["X_minus_high", "Y_minus_high", "X_minus_Y"])
    assert x["area"] == y["area"] and xy["area"] == 0
    assert min(x["energy"]) > 0 and min(x["pressure"]) >= 0 and x["shape"] < 0
    assert xy["volume"] < 0 and min(xy["rest"][1:]) > 0
    assert rows["high"]["shape"] == 0 and min(rows["high"]["energy"]) > 0


def test_unknown_gain_and_error_threshold():
    # Fix A gain to one unit. Match core ρ on the fixed-volume trial,
    # leaving the V sensitivity h to be tested on the two basis changes.
    for e, pressure in [(1, 0), (0, 1)]:
        area = -F(3, 4) * (e + pressure)
        volume = -F(3, 4) * (e + 3 * pressure)
        assert F(2, 3) * F(1, 2) * volume - area == F(1, 2) * e
    eps = F(1, 10000)
    assert 2 * (2 + F(2, 3) * 3) * 12 * eps < F(1, 10)
    # Sum of absolute energy coefficients at radius 2 is 2*(9+12+9).
    # Each site energy uses at most 3 sign probabilities per preparation.
    assert 60 * 3 * 2 * eps < F(12, 5)
