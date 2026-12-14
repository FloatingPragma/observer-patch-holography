"""Geometry identifiability with a common lapse and two independent shifts."""

import json
from math import log
import numpy as np
import pytest
from .history_check import compare
from . import speed_area as a


def test_inversion():
    d = a.read()
    compare(d, json.loads(a.OUT.read_bytes()))
    for row in d["synthetic"].values():
        np.testing.assert_allclose(row["recovered"], row["input"], atol=1e-12)
        np.testing.assert_allclose(row["held"], row["signals"][4:], atol=1e-12)
        predicted = np.array(d["angle_only"]) @ row["signals"][::2]
        np.testing.assert_allclose(
            predicted, np.array(row["input"])[[0, 2, 3]], atol=1e-12
        )
    assert d["error_gains"]["shape"] < 9.094
    assert d["error_gains"]["volume"] < 7.854
    assert d["error_gains"]["angle_only_shape"] < 20.463
    targets = d["fixed_volume_if_stationary"]
    np.testing.assert_allclose(targets["inner"]["eta_A_shape"][0], 3 * log(2) / 3200)
    np.testing.assert_allclose(
        targets["inner"]["shape_over_kappa"], [4.5, 45 / 16, 35 / 18]
    )
    x, y = [np.array(targets[k]["shape_over_kappa"]) for k in ("inner", "middle")]
    np.testing.assert_allclose(x / y, [2, 15 / 11, 35 / 31])
    np.testing.assert_allclose(-x, targets["even_inner"]["shape_over_kappa"])


def test_unconstrained_refraction():
    data = a.read()
    left, right, _ = data["wave_settings"]
    d, e = [r["elasticity"] for r in (left, right)]
    with pytest.raises(ValueError):
        a.shape_weights(left, left)
    for u, v in ((0.0, 0.0), (-0.03, 0.004), (0.25, -0.78)):
        shape = 0.06
        common = -0.014
        obs = np.array(
            [shape - 3 * u, common + (d - 2) * u, shape - 3 * v, common + (e - 2) * v]
        )
        assert abs(data["shape_weights"] @ obs - shape) < 1e-14
        obs[1] += 0.01
        assert (
            abs(
                data["shape_weights"] @ obs
                - shape
                - 0.01 * data["bias_per_relative_delay"]
            )
            < 1e-14
        )

    # Same d at both settings. Changing shape and shifting both q values
    # gives identical readings after a common change of time origin rate.
    def signals(B, C, u, v):
        return np.array([B - 3 * u, C + (d - 2) * u, B - 3 * v, C + (d - 2) * v])

    np.testing.assert_allclose(
        signals(0, 0, 0.1, 0.2), signals(0.09, (2 - d) * 0.03, 0.13, 0.23)
    )
