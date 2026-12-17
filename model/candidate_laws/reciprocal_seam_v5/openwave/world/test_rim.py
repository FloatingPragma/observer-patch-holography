"""Check the same-copy counts, blind two-contact prediction and controls."""

import json
from math import hypot, pi, sin

import numpy as np
import pytest
from flint import arb, ctx

from . import rim


def test_opening_and_control():
    raw = rim.report()
    old = json.loads(rim.OUT.read_bytes())
    assert raw["manifest"] == old["manifest"]
    assert raw["colour_control"] == old["colour_control"] == [0.0] * 4
    assert [c["mass"] for c in raw["cells"]] == [1536, 1536, 1024]
    for i, (row, saved) in enumerate(zip(raw["cells"], old["cells"], strict=True)):
        assert row["mass"] == saved["mass"] and row["rim_inputs"] == saved["rim_inputs"]
        assert (
            row["start_51_at_zero"]
            == saved["start_51_at_zero"]
            == (512 if i == 2 else 0)
        )
        inputs = {tuple(v[:3]): v[-1] for v in row["rim_inputs"]}
        assert inputs[4, 1, 3] == 128  # same isolated input even when I10 differs
        assert inputs.get((5, 4, 0), 0) == (256 if i < 2 else 0)
        for key in ("plus_three", "held_plus_four"):
            assert row[key] == pytest.approx(saved[key], abs=1e-13, rel=0)
    rates, held = rim.mix(raw["cells"], [3, 3, 2])
    g = pi / 4
    w = hypot(g, 9 / 216)
    p = (g * sin(w) / w) ** 2
    assert rates == pytest.approx(
        np.array([p, 2 * p * (1 - p), (g * sin(2 * w) / w) ** 2]) / 8, abs=1e-13, rel=0
    )
    assert held == pytest.approx(0.062380783163124, abs=1e-13, rel=0)
    assert rates[2] - rates[1] > 0.062
    with pytest.raises(ValueError, match="No signed pulse"):
        rim.forecast(raw["colour_control"][:3])


def test_held_and_lift():
    cells = json.loads(rim.OUT.read_bytes())["cells"]
    with ctx.workprec(128):
        for weights in ([3, 3, 2], [2, 1, 4], [5, 2, 1]):
            rates, held = rim.mix(cells, weights)
            assert abs(rim.forecast(rates)[3] - held) < 1e-13
            bounds = [arb(r, 1e-7) for r in rates]
            a, g, chi, predicted = rim.forecast(bounds)
            assert abs(a - arb(weights[2]) / sum(weights)) < 4e-6
            assert abs(g - arb.pi() / 4) < 6.1e-6 and abs(chi - arb(1) / 108) < 3.5e-5
            assert abs(predicted - held) < 2.4e-5
            if weights == [3, 3, 2]:
                _, long_g, long_chi, alternative = rim.forecast(bounds, reflected=True)
                assert alternative < held - 0.001
                # Reflected coefficients still reproduce the detector at 9.
                w = (long_g**2 + (9 * long_chi / 2) ** 2).sqrt()
                p = (long_g * w.sin() / w) ** 2
                assert all(
                    r in ref / 8
                    for r, ref in zip(
                        rates,
                        [p, 2 * p * (1 - p), (long_g * (2 * w).sin() / w) ** 2],
                        strict=True,
                    )
                )
