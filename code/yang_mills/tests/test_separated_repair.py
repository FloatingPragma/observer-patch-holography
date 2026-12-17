"""Use the full three-bit space to test the two-group estimate."""

import json
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import separated_repair as separated


def oracle(r):
    bits = np.array(list(product((-1, 1), repeat=3)))
    p = (1 + r * bits[:, 0] * bits[:, 1]) / 8
    root = np.sqrt(p)
    readings = root[:, None] * bits / 2

    def generator(columns):
        rest = np.delete(bits, columns, axis=1)
        same = np.all(rest[:, None, :] == rest[None, :, :], axis=2)
        proj = np.outer(root, root) * same / (same @ p)[:, None]
        np.testing.assert_allclose(proj @ proj, proj, atol=1e-13)
        return np.eye(len(root)) - proj

    return readings, generator


@pytest.mark.parametrize("r", [-0.9, -0.5, -0.1, 0, 0.1, 0.5, 0.85])
def test_local_and_shared(r):
    data = separated.pair(r)
    obs, gen = oracle(r)
    a, b = gen(1) + gen(2), gen(0)
    v, y, z = obs.T
    np.testing.assert_allclose(a @ v, 0, atol=1e-14)
    np.testing.assert_allclose(b @ (y - z), 0, atol=1e-14)
    gap = np.linalg.eigvalsh(a + b)[1]
    comm = np.linalg.norm(a @ b - b @ a, ord=2)
    assert data["gap"] == pytest.approx(gap)
    assert data["commutator"] == pytest.approx(comm)
    delay = expm(-a - b)
    np.testing.assert_allclose(v @ delay @ obs[:, 1:], [data["near"][0], 0], atol=1e-13)
    delta = v @ (delay - delay @ delay) @ (y - z)
    assert delta == pytest.approx(data["contrast"])
    assert abs(delta) <= 3 * comm / 4 + 1e-14
    assert (abs(delta) < 1e-14) == (r == 0)
    # A joint replacement of x and y commutes with the update of z but touches both probes.
    joint = gen([0, 1])
    assert np.linalg.norm(joint @ gen(2) - gen(2) @ joint) < 1e-13
    both = expm(-joint - gen(2))
    assert v @ (both - both @ both) @ (y - z) == pytest.approx(data["one_joint_update"])


def test_floor_and_release():
    d = F(1, 10**13)
    assert separated.floor(d, 0) == F(1, 7500000000000)
    assert separated.floor(-d, d / 8) == F(2, 3) * d
    assert separated.floor(d, d / 4) == 0
    assert separated.floor(d, 0, d) == 0
    with pytest.raises(ValueError):
        separated.floor(d, -d)
    with pytest.raises(ValueError):
        separated.pair(1)
    saved = json.loads((ROOT / "receipts/separated_repair.json").read_bytes())
    report = separated.report()
    for key in ("calibrated_lower_bound", "error_threshold_per_entry"):
        assert saved[key] == report[key]
    for a, b in zip(report["controls"], saved["controls"], strict=True):
        for key, value in a.items():
            assert value == pytest.approx(b[key])
