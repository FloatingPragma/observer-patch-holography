"""Forecast both later observations, then change only the hidden colour comparison."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import bridge_cost as b
from .test_fragment_meter import above

D = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())


def test_readings():
    b.verify(b.read(), D)
    assert D["unit"] == 10**13
    p = np.array(D["success"])
    preds = np.array(D["predictions"])
    for name in ("split", "rotated"):
        early = np.array(D[name]["early"])
        assert abs(early.sum(0) - p).max() <= 5
        for j, key in enumerate(("odd", "transfer")):
            if name == "rotated" and key == "odd":
                continue
            # Predicted from the two early cuts. Late answers on different copies.
            assert abs(preds[:, j] @ early - D[name][key]).max() < 5
    assert D["split"]["early"] == D["rotated"]["early"]
    assert D["split"]["transfer"] == D["rotated"]["transfer"]


def test_limits():
    # Exact integer comparisons. Allow 1e-11 in each joint rate.
    p = D["success"]
    above(p, 373_000_000 + 1600)
    for key, lo, hi in (("odd", 3279, 3697), ("transfer", 1717, 2830)):
        bank = D["split"][key]
        above(
            [10000 * x - lo * q for x, q in zip(bank, p, strict=True)],
            1600 * (10000 + lo),
        )
        above(
            [hi * q - 10000 * x for x, q in zip(bank, p, strict=True)],
            1600 * (10000 + hi),
        )
    delta = [
        10000 * (v - u) - 38 * q
        for v, u, q in zip(D["rotated"]["odd"], D["split"]["odd"], p, strict=True)
    ]
    above(delta, 1600 * 20038)


def test_contact_and_colour():
    # Diagonalize neither contact nor sweep. Exponentiate both writes.
    h = np.pi / 4 * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for q in (0, 1, 3, 4):
        a = expm(-1j * (h + np.diag([0, q * q / 108])))
        np.testing.assert_allclose(abs(a[1, 0]) ** 2, b.move(q), rtol=0, atol=2e-15)
    swaps, d = b.e.projection()
    assert abs(d @ swaps[2] @ d - 1 / 3) < 1e-14
    # With two uppers the transfer vanishes despite a finite exchange cost.
    np.testing.assert_allclose(b.predict(0, 0), [0.25, 0], atol=1e-14, rtol=0)
    assert min(b.predict(a, c)[0] for a, c in b.PAIRS) > 0.2499999


def test_replay_only_tolerates_port_rounding():
    trial = json.loads(json.dumps(D))
    trial["success"][0] += 1
    b.verify(trial, D)
    trial["success"][0] += 1
    with np.testing.assert_raises(ValueError):
        b.verify(trial, D)
    with np.testing.assert_raises(ValueError):
        b.verify(dict(D, unit=D["unit"] + 1), D)
