"""Independent checks of the central action gate, count decoding and controls."""

import json
from itertools import combinations_with_replacement
from math import asin, cos, log2, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad

from . import mask


def test_radial_integral_and_entropy():
    # Integrate in polar angle instead of the frozen finite receiver rule.
    r = asin(float(mask.R))
    slope = quad(
        lambda t: (
            16
            / (28 * pi)
            * sin(t) ** 2
            * cos(t)
            * (cos(t) - cos(r))
            / sin(r)
            * (1 / 6 - sin(t) ** 2 / 3)
        ),
        0,
        r,
    )[0]
    assert abs(slope - float(mask.C)) < 1e-19
    assert abs(float(mask.C) - 2 / (315 * pi) * sin(r) ** 4 * cos(r)) < 1e-21

    # Wait probability is independent of activation and is a distinct symbol.
    def bits(t, a):
        return -sum(p * log2(p) for p in [1 - t, t * (1 - a), t * a / 2, t * a / 2])

    assert abs(bits(0.125, 0.82) - bits(0.125, 0.18) - 0.125 * 0.64) < 1e-14


def test_mask():
    data = json.loads((mask.HERE / "mask.json").read_text())
    assert mask.run() == data
    ray = np.array([1.0, 0.6, 0.8, 0])
    props = {
        "ray": np.outer(ray, ray),
        "mixture": np.diag([0, 1, 1, 1]),
        "shuffle": np.zeros((4, 4)),
    }
    for key, tensor in props.items():
        row = data[key]
        for (i, j), (x, e) in zip(
            combinations_with_replacement(range(4), 2), row["tensor"], strict=True
        ):
            assert abs(x - tensor[i, j]) < e < 0.09
        for setting, game, (x, e) in zip(
            data["normal_gain"], row["journal"], row["normal"], strict=True
        ):
            f = np.array([float(mask.F(a)) for a in setting])
            n, d = f[:4], f[-1]
            actual = game["proposals"] - game["misses"]
            assert game["misses"] > 0 and game["wait"] > 0
            observed = np.array(game["labels"], dtype=object)
            assert np.all(observed.sum(axis=1) + game["wait"] == actual)
            delta = observed[0, :2].sum() - observed[1, :2].sum()
            C = 2 / (315 * pi * 8**4) * sqrt(63 / 64)
            assert abs(18 * delta / (d * d * actual * C) - x) < 1e-9
            assert abs(x - n @ tensor @ n) < e < 0.041
        p, w = row["forecast"]
        x, e = row["normal"][-1]
        assert abs(p - x) < row["forecast_minus_held"][1] < 0.085
        assert w < 0.075
        if key != "shuffle":
            u, e0 = row["independent_unsigned"]
            shift = int(key == "mixture")
            assert abs(u - shift - p) < w + e0
            assert abs(u - shift - x) < e + e0
            if shift:
                assert u - e0 > p + w
        else:
            assert abs(x) < e
            assert x + e < data["ray"]["normal"][-1][0] - e
