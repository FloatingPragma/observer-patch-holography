"""The source slope and opposite clock effects from the deposited counts."""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def test_phase_slope():
    data = json.loads((HERE / "readings.json").read_bytes())
    dark = json.loads((HERE.parent / "stationary/readings.json").read_bytes())
    f = (dark["odd"][0] - dark["odd"][1]) / dark["scale"]
    assert abs(f - data["overlap"]) < 1e-10
    u = 2 * np.array(data["source_counts"]) / data["N"] - 1
    for row, v in zip(u, [1, 0.5], strict=True):
        assert np.max(abs(np.linalg.norm(row, axis=1) - v * f)) < 2e-6
        # At pi/2 the dressed odd probability slope equals Y/2.
        assert abs(row[1, 1] / 2 - v * f / 2) < 1e-6
        assert abs((row[0, 0] - row[2, 0]) / 2 - v * f) < 2e-6
        p = (1 + v * f) / 2
        # The spectrum is fixed; an odd-only observer does change entropy.
        assert 0 < 1 - p < p < 1
        assert np.log(p / (1 - p)) > 0


def test_clocks():
    data = json.loads((HERE / "readings.json").read_bytes())
    launch = set(data["tour"])
    shifts = []
    for i, c in enumerate(data["clocks"]):
        assert launch.intersection(c["owners"]) == {62}
        rates = {}
        for key, z in c["readings"].items():
            x = 2 * np.asarray(z["counts"]) / data["N"] - 1
            phases = np.unwrap(np.arctan2(x[..., 1], x[..., 0]), axis=0)
            d = np.mean(phases[1] - phases[0])
            low, high = z["elapsed"]
            assert low < d < high
            assert low < -sum(z["seam"]) * 3 * 24 / (108e9) < high
            rates[key] = d
        assert abs(rates["even"] - rates["odd"]) < 5e-6
        ratio = rates["even"] / rates["empty"]
        assert 0.9558 < ratio < 0.9559 if i == 0 else 1.1494 < ratio < 1.1496
        shifts.append(rates["even"] - rates["empty"])
    assert abs(shifts[0] - shifts[1]) < 6e-6
