"""Independent sweep and timing checks for continuously moving fragments."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import continuous_split as c
from . import fragment_meter as f


def test_all_five_divisions():
    data = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    check(c.read(), data)
    values = np.array([row["sums"] for row in data["divisions"]])
    assert np.all(values.argmin(axis=0) == 2)
    assert np.all(values.min(axis=0) - 2 * (c.SHIFT + c.ALLOWANCE) > c.FLOORS)
    assert 3.48149 < sum(data["stationary_six"]) < 3.48150


def test_continuous_motion_and_reset():
    # Direct four-layer exponentials on the 120 signed words on each side.
    reset = []
    for start in [0, 6]:
        _, d, u = c.p.half(6, start, return_sweep=True)
        sweep, _, _, info = f.half(start == 0)
        np.testing.assert_allclose(sweep, u.toarray(), atol=2e-14, rtol=0)
        assert abs(info["least"] - c.stationary(d, u)) < 1e-11
        first = np.linalg.eigvalsh(d.toarray())[0]
        reset.append(first)
        total = d.toarray()
        for k, h in enumerate(c.averages(d, u), 2):
            power = np.linalg.matrix_power(sweep, k - 1)
            total += power.conj().T @ (d @ power)
            np.testing.assert_allclose(h, total / k, atol=1e-13, rtol=0)
            assert np.linalg.eigvalsh(h)[0] > first + 0.14
    # A fresh minimizing product every sweep invalidates the new floor.
    assert sum(reset) < 2.872 < c.FLOORS[0]
