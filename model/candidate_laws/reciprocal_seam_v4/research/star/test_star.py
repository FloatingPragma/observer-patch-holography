"""Resolve all 24 occupied reports independently of the five-arm calculation."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...charts import pulse
from ...runner import check
from . import study


def test_full_expansion_and_reciprocal_reports():
    result = study.run()
    check(result, json.loads(Path(__file__).with_name("readings.json").read_bytes()))
    cols = list(study.expanded())
    assert len({w for w, _, _ in cols}) == 25
    price = np.zeros((25, 3))
    compressed = np.zeros((25, 5))
    for k, (word, j, u) in enumerate(cols):
        q = [CHARGE_THIRDS[x] for x in word]
        price[k] = -np.array(q[1:])
        assert sum(price[k]) == q[0]
        np.testing.assert_array_equal(price[k], study.WRITES[j])
        compressed[k, j] = u
    np.testing.assert_allclose(compressed.T @ compressed, np.eye(5), atol=1e-14)
    vac = compressed[:, 0]
    for t in result["trials"]:
        target = (
            compressed[:, 1]
            if t["placements"] == "centre"
            else compressed[:, 1:].sum(axis=1) / 2
        )
        h = np.diag(np.sum((price + t["background"]) ** 2, axis=1) / 108)
        h += np.pi / 4 * np.outer(vac - target, vac - target)
        for obs in t["reports"]:
            end = expm(-1j * obs["count"] * h) @ vac
            np.testing.assert_allclose(
                abs(compressed.T @ end) ** 2, obs["probabilities"], atol=2e-13, rtol=0
            )
            np.testing.assert_allclose(
                abs(end) ** 2 @ price, obs["writes"], atol=2e-13, rtol=0
            )


def test_common_gauge_and_cyclic_orientation():
    for p in range(12):
        turn = pulse(p, np.pi / 6)
        colour = np.linalg.det(turn[:3, :3])
        weak = np.linalg.det(turn[3:, 3:])
        assert abs(colour * weak - 1) < 1e-13 and abs(colour - 1) > 0.5
    signs = {w: np.sign(a) for w, j, a in study.expanded() if j}
    for (a, b, c, d), v in signs.items():
        assert signs[(a, c, d, b)] == v
        assert signs[(a, b, d, c)] == -v


def test_gradient_blindness_and_vacuum_loss():
    unit = study.compare(False, (0, 0, 0))["reports"][2]
    assert unit["probabilities"][0] < 0.00032
    for m in (-4, 0, 1, 4):
        obs = study.compare(False, (m, 1, -m - 1))["reports"][2]
        np.testing.assert_allclose(
            unit["probabilities"], obs["probabilities"], atol=1e-13
        )
    mixed = study.compare(True, (0, 1, -1))["reports"][2]
    assert mixed["probabilities"][0] < 0.003
    assert mixed["writes"][1] - mixed["writes"][2] > 0.18
    assert study.reset(False, (0, 1, -1))["left_over"] == 0
    assert study.reset(True, (0, 1, -1))["left_over"] > 0.0037
