"""Current comparisons from spatial fringes, separately from the central eigenray."""

import json
from math import atan2, cos, sin, sqrt
import numpy as np
import pytest
from . import timelike_probe as t


def test_records():
    d = json.loads(t.OUT.read_bytes())
    actual = t.read()
    assert (
        d["manifest_sha256"] == actual["manifest_sha256"]
        and d["holders"] == actual["holders"]
    )
    assert d["error_per_probability"] == actual["error_per_probability"]
    waves = json.loads(t.Path(t.waves.__file__).with_suffix(".json").read_bytes())
    for arm, old, source, lo, hi in zip(
        actual["arms"],
        d["arms"],
        waves["charged"],
        (0.00085, 0.0080),
        (0.00091, 0.00804),
        strict=True,
    ):
        assert old["f"] == arm["f"] == source["f"]
        p = source["transfer"]
        c0 = sqrt((5 * sum(source["records"][0]["returns"][0]) - 1) / 2)
        assert abs(arm["k0"] - old["k0"]) < 1e-12
        for pair, stored in zip(arm["pairs"], old["pairs"], strict=True):
            for a, b in zip(pair, stored, strict=True):
                for name in a:
                    np.testing.assert_allclose(a[name], b[name], rtol=0, atol=2e-12)
                x, y = (5 * z - 1 for z in a["fringe"])
                k = atan2(y, x)
                assert abs(k - a["pitch"]) < 2e-12
                v = p * sin(k) / sqrt(1 - (c0 - p * (1 - cos(k))) ** 2)
                np.testing.assert_allclose(a["current"], v, rtol=0, atol=5e-12)
                h, j = map(np.array, a["hits"])
                assert abs(j[1:3].sum() - 0.2) < 2e-13
                assert abs(5 * (j[1] - h[1]) - v) < 5e-12
        assert abs(arm["pairs"][1][0]["current"][1] - 0.5) < 1e-12
        assert lo < arm["departure"][0] < arm["departure"][1] < hi
        np.testing.assert_allclose(
            old["departure"], arm["departure"], rtol=0, atol=1e-11
        )


def test_unknown_origin_and_synthetic_controls():
    def make(k, shift):
        v = (k + shift) / sqrt(0.008 + 2 * (k + shift) ** 2)
        return dict(
            fringe=[(1 + cos(k)) / 5, (1 + sin(k)) / 5],
            hits=[[0, 0.1], [0, 0.1 + v / 5]],
        )

    for shift in (-0.001, 0, 0.001):
        pairs = [[make(k, shift), make(-k, shift)] for k in (0.025, 0.05, 0.1)]
        a, b = t.residual(pairs, t.ERROR)
        assert a < 0 < b
    with pytest.raises(ValueError):
        t.residual(pairs, 0.2)
    pairs[1] = pairs[0]
    with pytest.raises(ValueError):
        t.residual(pairs, 0)
