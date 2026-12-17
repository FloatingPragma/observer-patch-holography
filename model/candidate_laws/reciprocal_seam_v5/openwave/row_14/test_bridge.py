"""Line leakage, calibrated hop and head-overlap controls."""

import json

import numpy as np

from . import bridge as b


def test_common_appointment():
    data = b.report()
    stored = json.loads((b.HERE / "bridge.json").read_bytes())
    for key in ("manifest", "homes", "unit", "order"):
        assert data.pop(key) == stored.pop(key)
    for key, value in data.items():
        np.testing.assert_allclose(value, stored[key], atol=3, rtol=0)
    g = np.pi / 4
    w = np.hypot(g, 1 / 24)
    h = (g * np.sin(w) / w) ** 2
    assert abs(h - data["contact_h"] / b.u.UNIT) < 1e-8
    pair, switch = (np.array(data[k]) / b.u.UNIT for k in ("pair", "switch"))
    np.testing.assert_allclose(h * pair, switch, rtol=0, atol=1e-8)
    assert max(pair) + b.ERROR < 0.084
    assert data["direct_cap"] / b.u.UNIT < 0.000111
    assert max(data["fraction_cap"]) / b.u.UNIT < 0.0032
    floors = np.array(data["floor_after_change"]) / b.u.UNIT
    assert min(floors - [3.982, 3.508]) > 0
    assert min(np.array(data["delayed_after_change"]) / b.u.UNIT - floors) > 1.8


def test_same_switch_rate_different_overlap():
    # Synthetic fixed pair weights and unchanged local unitary, distinct heads.
    pair = np.array([0.04, 0.16])
    h = 0.46
    switch = h * pair
    first = np.array([np.sqrt(pair[0]), 0.0])
    for second in [np.array([0.0, 0.4]), np.array([0.4, 0.0])]:

        def p(z, second=second):
            y = (1j * np.sqrt(h) * first + z * np.sqrt(1 - h) * second) / np.sqrt(2)
            return np.vdot(y, y).real

        amp = np.hypot(p(1) - p(-1), p(1j) - p(-1j)) / 2
        both, weights = b.infer(pair, switch, amp)
        assert abs(both - h * (first @ second) ** 2) < 1e-14
        np.testing.assert_allclose(
            weights, (first @ second) ** 2 / pair, atol=1e-14, rtol=0
        )
