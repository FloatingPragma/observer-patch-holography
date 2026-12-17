"""Binary channel, independent triangles and failure of a guided proper ruler."""

from itertools import combinations, product
from math import log1p

import numpy as np
import pytest

from . import rail_capacity as c
from .rail_motion import read


def test_certified_boundary_and_independent_ruler():
    d = read("rail_capacity")
    assert d == c.make()
    assert abs(d["held"]["shape"] - 14.16967243042655) < 1e-10
    assert d["anisotropic_shape_at_equal_volume"] > 16
    for row in d["panels"].values():
        assert row["fixed_mix_loss"] == 0
        assert row["reweighting_only"] > 0.8734
        assert row["same_delay_range_gap"] > 0.62
        J = np.array(row["capacity_curvatures"])
        for signs in product((-1, 1), repeat=6):
            D = np.zeros((4, 4))
            for (i, j), q in zip(
                c.PAIRS, 300 * (J + np.array(signs) * d["absolute_error"]), strict=True
            ):
                D[i, j] = D[j, i] = q
            B = c.gram(D)
            assert min(np.linalg.eigvalsh(B)) > 0
            x = np.vstack([np.zeros(3), np.linalg.cholesky(B)])
            area = sum(
                np.linalg.norm(np.cross(x[j] - x[i], x[k] - x[i])) / 2
                for i, j, k in combinations(range(4), 3)
            )
            V = abs(np.linalg.det(x[1:])) / 6
            for key, r in [
                ("area", area),
                ("volume", V),
                ("shape", area / V ** (2 / 3)),
            ]:
                low, high = row["bounds"][key]
                assert low <= r <= high
    with pytest.raises(ValueError):
        c.bounds(np.ones((4, 4)) - np.eye(4), 1e-4)


def test_independent_binary_mutual_information():
    # Direct entropy evaluation on every paired calibration at small exposure.
    def penalty(x):
        return ((1 + x) * log1p(x) + (1 - x) * log1p(-x)) / 2

    X = np.array(read("rail_reconstruction")["survey"]["positions"])[c.ORDER]
    G = np.array(read("rail_motion")["panels"]["P"]["directions"])
    from .rail_motion import prefix

    signals = read("rail_signals")
    m = (-prefix(signals["edges"]) @ G / 10)[c.ORDER]
    for i, j in c.PAIRS:
        for prob in (0.25, 0.5, 0.8):
            t = 0.001
            d = np.mean(
                [
                    prob * penalty(t * a)
                    + (1 - prob) * penalty(t * b)
                    - penalty(t * (prob * a + (1 - prob) * b))
                    for a, b in zip(m[i], m[j], strict=True)
                ]
            )
            predicted = prob * (1 - prob) * np.sum((X[i] - X[j]) ** 2) / 600
            assert abs(d / t**2 - predicted) < 1e-9
