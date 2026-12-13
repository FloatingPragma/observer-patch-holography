"""Test the crossover against uninterrupted rather than restarted fragments."""

import json
from pathlib import Path

import numpy as np

from . import continuous_split as isolated
from . import late_cost as d

DATA = json.loads(Path(d.__file__).with_suffix(".json").read_bytes())


def test_late_readings():
    d.verify(d.read(), DATA)
    assert DATA["unit"] == 10**9 and DATA["column"] == 6
    assert DATA["block_sweeps"] == 20 and DATA["stop_count"] == 8000
    rates = np.array(DATA["means"])
    assert rates.shape == (100, 4) and np.all((0 <= rates) & (rates <= DATA["unit"]))
    price = rates.sum(1) * 32 / DATA["unit"]
    cumulative = price.cumsum() / np.arange(1, 101)
    radius = 4 * 32e-6
    assert max(price[:30]) + radius < 3.468
    assert min(price[30:]) - radius > 3.482
    assert max(cumulative[:60]) + radius < 3.468
    assert cumulative[60] + radius < 3.481
    assert min(cumulative[61:]) - radius > 3.482
    assert abs(cumulative[-1] - 3.989175) < 1e-6
    assert abs(price[-1] - 5.321507) < 1e-6
    assert abs(price[0] - 2.674194) < 1e-6
    # The low first moment and joint minus frequencies persist even here.
    one = json.loads(Path(d.d.clock_alias.__file__).with_suffix(".json").read_bytes())
    two = json.loads(Path(d.d.__file__).with_suffix(".json").read_bytes())
    for k in ("holders", "priorities", "layers", "unit", "manifest"):
        assert DATA[k] == one[k] == two[k]
    np.testing.assert_allclose(
        DATA["final"],
        [one["fourth"]["real"][5], one["fourth"]["imag"][5], two["fourth"][5]],
        atol=2,
        rtol=0,
    )


def test_last_below():
    independent = json.loads(Path(isolated.__file__).with_suffix(".json").read_bytes())
    for k in ("holders", "priorities", "layers", "manifest"):
        assert independent[k] == DATA[k]
    assert independent["floors"][2] == 3.468
    assert sum(independent["stationary_six"]) + 0.00022 < 3.482
    # 1220 sweeps = 305 blocks of four or 20 blocks of 61. Only 6+6 needs
    # the longer certificate. Do not diagonalize or truncate the return.
    assert 61 * 20 == 305 * 4
    for row in independent["divisions"]:
        if row["left"] != 6:
            assert row["sums"][2] - 0.00022 > 3.52
    for start in (0, 6):
        _, h, u = d.p.half(6, start, return_sweep=True)
        power = np.eye(120)
        g = 0
        for _ in range(61):
            g += power.conj().T @ (h @ power)
            power = u @ power
        isolated.factor(g / 61 - 1.74065 * np.eye(120))
    assert 2 * (1.74065 - isolated.ALLOWANCE) > 3.481
