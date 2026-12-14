"""Hold the third synthetic ray out while changing the momentum origin.
The clock and angle slopes have absolute errors. Pitch calibrations are fixed.
"""

import json

import numpy as np

from . import speed_area as model


def test_alternating_carrier():
    data = json.loads(model.OUT.read_bytes())
    bands = data["wave_settings"]

    def survey(direction, offset):
        rows = []
        for c in bands:
            # q = direction*k + offset. Group speed here has a sign.
            q = direction * c["k"] + offset
            v = direction * c["speed"]
            d = c["elasticity"] * q / (direction * c["k"])
            rows.append(model.geometry(dict(c, k=q, speed=v, elasticity=d)))
        return np.vstack(rows)

    envelope = survey(1, 0)
    carrier = survey(1, np.pi)
    reverse = survey(-1, np.pi)
    np.testing.assert_allclose(survey(-1, 0), envelope, rtol=0, atol=1e-14)
    # Reversing the carrier too leaves qv and d unchanged. Both negative
    # phase lifts agree at every cell, though their inferred refractions differ.
    np.testing.assert_allclose(survey(-1, -np.pi), carrier, rtol=0, atol=1e-14)
    k = np.array([c["k"] for c in bands])
    np.testing.assert_allclose(
        np.exp(1j * (np.pi - k)), np.exp(-1j * (np.pi + k)), atol=1e-14, rtol=0
    )

    trial = data["synthetic"]["fixed_volume"]
    y = np.array(trial["signals"])
    np.testing.assert_allclose(envelope @ trial["input"], y, rtol=0, atol=1e-14)
    fit = np.linalg.solve(carrier[:4], y[:4])
    np.testing.assert_allclose(
        fit, [0.06217323, -0.02361788, 0.01647498, 0.00905405], atol=6e-9, rtol=0
    )
    assert abs(fit[0] + 3 * fit[1] + 0.00868040) < 5e-9
    held = carrier[4:] @ np.linalg.inv(carrier[:4])
    miss = held @ y[:4] - y[4:]
    np.testing.assert_allclose(miss, [-0.00432003, -0.00303520], atol=6e-9, rtol=0)
    assert np.all(abs(miss) > 0.001 * (1 + abs(held).sum(axis=1)))
    assert abs(reverse[0] @ fit - 0.10803647) < 6e-9

    # With no lapse or offset variation even the third setting cannot help.
    residual = held @ envelope[:4] - envelope[4:]
    assert np.max(abs(residual[:, :2])) < 1e-14
    assert np.linalg.det(residual[:, 2:]) > 0.018
