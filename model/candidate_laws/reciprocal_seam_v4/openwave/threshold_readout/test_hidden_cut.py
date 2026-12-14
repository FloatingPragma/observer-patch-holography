"""Checks on the subgap cancellation and its dependence on the measured fields."""

import json
from pathlib import Path

import numpy as np

from . import hidden_cut as h


RAW = json.loads(Path(h.__file__).with_suffix(".json").read_bytes())


def test_replay():
    h.verify(h.read(), RAW)
    assert RAW["holders"][3:7] == [1557804864, 1557804352, 1557806464, 1557806848]


def test_rank_loss_but_extended_inverse_bounded():
    clocks = json.loads(Path(h.clock.__file__).with_suffix(".json").read_bytes())
    for key, k in (("N", 0), ("P", 2)):
        d = RAW[key]
        gap = abs(clocks[key]["internal"]["gap"]) / clocks["unit"]
        lower = min(gap - d["centre"] / h.UNIT, d["centre"] / h.UNIT)
        distance = 2 * np.sin(lower / 2) - 1e-8
        assert distance > 0.000138
        low, high = np.array(d["side_spectra"]) / 1e7
        assert min(abs(low)) > 5e-6 and min(abs(high)) > 5e-6
        assert sum(low < 0) == k and sum(high < 0) == k + 1
        assert d["extended_min"] / 1e7 > 0.018
        # Supposing even a 1% larger resolvent product and allowing rounding.
        bound = (d["inverse_bound_100"] + 0.5) * 100 * 1.01
        assert h.RADIUS * bound / (1 - h.RADIUS / distance) < 0.81


def test_held_square_and_unprepared_control():
    for key in ("N", "P"):
        d = RAW[key]

        def slope(mode):
            x, y = np.array(d[mode]).T / h.UNIT
            return (x - y) / (2 * h.EPS)

        y = slope("terminal")
        assert max(abs(y[:8])) < 2e-6
        assert (
            y[8] > 0.24 and abs(y[8] - d["square_prediction_millionths"] / 1e6) < 2e-6
        )
        assert max(abs(slope("unprepared")[:8])) > 0.3
        assert d["tangent_norm_milli"] < 20000
    drive = 5 * np.sqrt(8) * 4.5
    assert drive < 64
    a = 2 * (64 + 20)
    assert 36 * h.EPS**2 * (2 * a**3 / 6 + a * 20**2) < 0.00007


def test_elimination_and_sensor_change():
    # Two undamped variables coupled through an action. Removing the
    # second yields a pole even though neither mode is resonant.
    for offset in (-1e-4, 0, 1e-4):
        k = np.array([[1 + offset, 1.0], [1.0, offset]])
        measured = np.linalg.inv(k)
        assert np.linalg.norm(measured, 2) < 2
        assert abs(measured[1, 0]) > 0.99
        if offset:
            assert abs(1 / measured[0, 0] - (1 + offset - 1 / offset)) < 1e-7
        else:
            assert measured[0, 0] == 0
            # A finite, invertible rephasing cannot restore a missing response.
            assert 4j * measured[0, 0] * (2 - 3j) == 0
