"""Compact checks of the paired local readings without the archive."""

import json
from pathlib import Path

import numpy as np

DATA = json.loads(Path(__file__).with_name("audit.json").read_bytes())


def test_first_return():
    change = DATA["changes"]
    assert change["55"]["gain"] == change["55"]["close"]
    assert not change["56"]["gain"] and not change["57"]["gain"]
    assert DATA["counts"][:3] == [
        [55, 0, 0, 6, 6],
        [56, 7, 7, 30, 30],
        [57, 19, 19, 72, 72],
    ]
    assert DATA["first_after_55"]["gain"] == 79
    assert DATA["blank_without_swap"]["hand"] == 356
    assert DATA["blank_without_swap"]["rate"] is None


def test_local_force():
    v = DATA["local"]
    assert v["corners"] == [153, 487, 491] and v["edges"] == [908, 909, 1769]
    z = np.asarray(v["rate"])
    assert not z[:2, 2].any() and np.linalg.norm(z[2, 2]) > 0.048
    # The three measured corner contributions in local seam order.
    a, b, c = ((3 * z[:, :, 3] - 2 * z[:, :, 1]) / 15).T
    steps = np.stack((b - a, a - c, b - c), axis=1)
    np.testing.assert_allclose(steps.cumsum(axis=0), v["closing"], atol=1e-12, rtol=0)
    np.testing.assert_allclose([0, -c[2], -c[2]], v["force491"], atol=1e-12, rtol=0)
    assert -c[2] > 0.0089
