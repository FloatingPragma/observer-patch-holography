"""Direct elimination, hidden-phase control and independent rate intervals."""

import json
from math import pi

import numpy as np
import pytest
from flint import acb, arb

from . import charged_probe as cp


def test_receipt_and_independent_price():
    saved = json.loads(cp.OUT.read_text())
    current = json.loads(json.dumps(cp.report()))
    for key in ("charged", "neutral"):
        old, new = saved.pop(key), current.pop(key)
        assert abs(old["held_at_six"] - new["direct_at_six"]) < 1e-11
        inputs, outputs = old.pop("rates"), new.pop("rates")
        assert inputs.keys() == outputs.keys()
        for k, v in inputs.items():
            np.testing.assert_allclose(v, outputs[k], atol=1e-12, rtol=0)
        for k, v in old.items():
            np.testing.assert_allclose(v, new[k], atol=1e-11, rtol=0)
    assert saved["manifest"] == current["manifest"]
    assert saved["edges"] == current["edges"]
    for key in ("exchange", "price", "predicted_pole"):
        np.testing.assert_allclose(saved[key], current[key], atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        [saved["exchange"], saved["price"]], cp.sm.calibration(), rtol=0, atol=1e-11
    )
    np.testing.assert_allclose(
        saved["predicted_pole"], cp.trial(True)["pole"], rtol=0, atol=1e-11
    )
    assert abs(cp.price(pi / 4, -0.05) + cp.price(pi / 4, 0.05)) < 1e-13


@pytest.mark.parametrize("charged", [False, True])
def test_native_six_placements_and_held_control(charged):
    s, order, _ = cp.panel(charged)
    m = np.column_stack([s.evolve(2, np.eye(6)[j])[order] for j in order])
    raw = cp.record(charged)
    # Independent unknown efficiencies and a lost absolute phase.
    data = cp.decode(
        {
            k: np.array(row) * gain
            for (k, row), gain in zip(raw.items(), (0.3, 0.8, 0.6, 0.2), strict=True)
        }
    )
    m *= abs(m[0, 0]) / m[0, 0]
    assert abs(m[4, 4] - data[-1]) < 1e-12
    for z in (1, 1j, -1, -1j, np.exp(0.3j)):
        reduced = m[:4, :4] + z * m[:4, 4:] @ np.linalg.solve(
            np.eye(2) - z * m[4:, 4:], m[4:, :4]
        )
        # The AD row of the outer product cancels in this quotient.
        d = reduced[0]
        assert abs(d[1] * d[2] / (d[0] * d[3]) - cp.connected(data, z)) < 1e-12
    for phase in (0, 1, -1, 1j):
        for n in (1, 2, 3, 7):
            x = np.linalg.matrix_power(m, n)[0]
            direct = abs(x[0] + phase * x[1]) ** 2 / (1 + abs(phase) ** 2)
            assert abs(direct - cp.forecast(data, n, phase)) < 1e-11
    flip = m.copy()
    flip[4:] *= -1
    assert np.array_equal(m[:4], flip[:4])
    altered = abs(sum((flip @ flip)[0, :2])) ** 2 / 2
    assert abs(altered - cp.trial(charged)["flipped_at_four"]) < 1e-12
    assert altered - raw["later"][1] > 0.12


def test_rate_bounds():
    i = acb(0, 1)
    phases = []
    for charged in (False, True):
        raw = {
            k: [arb(y, "0.00001") for y in row] for k, row in cp.record(charged).items()
        }
        data = cp.decode(raw, i)
        a = abs(data[3])
        peak = 2 * (1 + a) / (1 - a)
        held = cp.forecast(data, 3, i)
        if charged:
            assert 11.68 < peak < 11.70 and 0.370 < held < 0.379
        else:
            assert 11.65 < peak < 11.67 and 0.388 < held < 0.394
        phases.append((cp.ratio(raw["ac"], i) ** 2 / cp.ratio(raw["bc"], i)).arg())
    g = -phases[0] / 2
    assert 0.785 < g < 0.786

    def phase(d):
        w = (g * g + d * d).sqrt()
        return 2 * ((d * w.tan() / w).atan() - d)

    assert phase(8 * arb(".0090")) < phases[1] - phases[0] < phase(8 * arb(".0095"))
