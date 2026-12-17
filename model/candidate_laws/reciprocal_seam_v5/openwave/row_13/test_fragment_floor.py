"""Two conservation bounds with an independent charge and colour control."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import fragment_floor as f


def test_undisturbed_release():
    root = Path(f.__file__).parent
    record = json.loads((root / "fragment_floor.json").read_bytes())
    reference = json.loads((root.parent / "row_14/selector.json").read_bytes())
    data = f.report()
    for k in data.keys() - {"N", "P"}:
        assert data[k] == record[k]
        if k != "price_columns":
            assert data[k] == reference[k]
    for arm, held, signs, lo in (
        ("N", 4, (1, -1, -1, 1, 1), (0.820, 2.477)),
        ("P", 5, (1, 1, -1, 1, 1), (1.009, 2.127)),
    ):
        item = data[arm]
        assert item.keys() == record[arm].keys()
        for key, value in item.items():
            np.testing.assert_allclose(value, record[arm][key], rtol=0, atol=5)
        low = np.asarray(item["minimum"]) / data["unit"]
        assert np.all(np.asarray(item["next"]) / data["unit"] - low > [0.035, 0.32])
        line = reference[arm]["target"]
        assert abs(low.sum() - line[0] / data["unit"]) < 1e-7
        np.testing.assert_allclose(item["shells"], line[1:6], rtol=0, atol=4)
        h, t, control_t = np.array(item["layout_tags_control_tags"]) / data["unit"]
        assert abs(t - line[6] / data["unit"]) < 1e-7
        assert abs(h - 6 * control_t) < 1e-7 and t > 0.1655 and control_t > 0.095
        # A split with the same layout readings and many simultaneous tags fails.
        cost = np.array(item["control"]) / data["unit"]
        assert np.all(cost - f.ERROR > lo)
        assert np.all(
            np.array(item["signed_shell_bounds"]) * signs / data["unit"] > 0.0038
        )
        ceiling, _, multiplier = f.TEST[held]
        upper = np.array(item["ceiling"]) / data["unit"]
        floor = np.array(item["split_floor"]) / data["unit"]
        assert low[0] + f.ERROR[0] < ceiling
        assert np.all(floor > lo) and np.all(upper < lo)
        assert np.all(floor - upper > [0.009, 0.026])
        witness = (floor[0] - ceiling) / multiplier[0]
        assert witness > 0.0815
        assert (sqrt(2 * witness / 3) - sqrt(f.OUTSIDE)) ** 2 > 0.0472

    minimum = np.array(data["N"]["minimum"]) / data["unit"]
    n_lower = minimum * (1 - f.OUTSIDE) - f.ERROR
    p_upper = np.array(data["P"]["ceiling"]) / data["unit"]
    assert n_lower.sum() - p_upper.sum() > 0.121
    p_minimum = np.array(data["P"]["minimum"]) / data["unit"]
    assert p_minimum[0] * (1 - f.OUTSIDE) - f.ERROR[0] > f.TEST[4][0] + 0.178
    assert n_lower[1] > p_upper[1] + 0.313


def test_error_budget():
    trace = f.u.cost_error()
    assert trace < 0.000121 and 0.0001 / (1 - 1 / sqrt(3)) < f.OUTSIDE
    assert 7 * trace + 0.00004 * 36 / 3 + 0.00001 < f.ERROR[0]
    assert 13 * trace + 0.00004 * 4 * pi + 0.00001 < f.ERROR[1]
