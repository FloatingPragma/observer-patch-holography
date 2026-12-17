import json
from math import sqrt

import numpy as np
import pytest

from . import cell_field as field
from .test_motion import same, saved


def test_live():
    d = field.make()
    same(json.loads(json.dumps(d)), saved("cell_field"))
    assert d["max_signed_layer_forecast_error"] < 2e-11
    assert d["sample_allowance_signed_layers"] < 0.00045
    x = d["from_57_to_60"]
    assert x["ash"]["mean_signed_layers"] > 0.0079
    assert x["ash"]["change_separate_copies"] < -0.068
    assert x["oak"]["mean_signed_layers"] < -0.0062


def test_controls():
    d = saved("cell_field")
    f = np.array(d["flux"])
    h = np.array(d["upper"])
    for k, (a, b) in enumerate(d["edges"]):
        assert np.array_equal(np.delete(f[a - 1], k), np.delete(f[b - 1], k))
        assert h[a - 1] != h[b - 1]
    assert d["price_units"][0] == d["price_units"][4] == 3
    assert np.linalg.matrix_rank(f - f[6]) == 6
    q = d["crossing"]
    one, two, three = d["from_seven_per_write"]
    assert one["full"] == pytest.approx(one["centred"])
    assert two["centred"] == pytest.approx(q + 2 * q * q)
    assert two["centred"] - two["full"] == pytest.approx((1 - 2 / sqrt(5)) * q * q)
    assert ((two["full"] - two["flip"]) / (2 * q * q) - 1) == pytest.approx(1 / sqrt(5))
    assert three["full"] == pytest.approx(d["conditionals_57_to_60"][6]["full"])
    for row in d["conditionals_57_to_60"]:
        assert row["full"] == pytest.approx(
            row["centred"] + d["normal_height2"] * (row["flip"] - row["centred"])
        )
