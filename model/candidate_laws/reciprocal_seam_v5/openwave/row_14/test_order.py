"""Threshold perturbations on the split launch and adverse reordering controls."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import order as o


def test_split_price_order():
    result = o.report()
    path = Path(o.__file__)
    receipt = json.loads(path.with_suffix(".json").read_bytes())
    replay = json.loads(path.with_name("recoil.json").read_bytes())
    for key in result.keys() - {"N", "P"}:
        assert result[key] == receipt[key]
    for key in ("homes", "manifest", "unit"):
        assert result[key] == replay[key]
    assert result["width"] == replay["width"]
    assert result["draws"] == replay["draws_each"]
    delta = 2e-5
    assert (2 + delta) * delta * 25 + 1e-7 + 0.098 < o.GUARD
    assert (
        o.u.cost_error() + 2 * (2 + delta) * delta * (1 + delta) ** 4 + 1e-6
        < o.MASS_ERROR
    )
    for key, gap in (("N", 0.000030), ("P", 0.000139)):
        a = result[key]
        for field in a:
            assert abs(a[field] - receipt[key][field]) <= 3
        assert a["lines"] == 1260
        assert a["least_gap"] / result["unit"] < 0.000003
        assert a["top_gap"] / result["unit"] > 2 * o.GUARD
        assert a["guarded_floor"] / result["unit"] - o.MASS_ERROR > gap
        assert abs(a["copy_shift"] - replay[key]["copy_change"][0][0][2]) <= 2
        assert a["flip_shift"] / result["unit"] < -0.30
        tv = a["line_total_variation"] / result["unit"] + 0.000204
        drop = -a["flip_shift"] / result["unit"] - 0.0074
        assert drop > 1.32 * 2 * tv


def test_close_price_and_reversed_order_controls():
    price = np.array([0.0, 0.09, 0.5, 1.0])
    change = np.array([0.2, -0.1, 0.05, -0.15])
    assert min(np.cumsum(change)[:-1]) > 0
    assert o.prefix_floor(price, change, 0.04) > 0
    # A permitted swap makes the second nominal line the new lowest.
    assert o.prefix_floor(price, change, 0.1) == pytest.approx(-0.1)
    assert o.prefix_floor(price, -change, 0.04) < 0
    with pytest.raises(ValueError, match="gap"):
        o.prefix_floor(price, change, 0.25)
