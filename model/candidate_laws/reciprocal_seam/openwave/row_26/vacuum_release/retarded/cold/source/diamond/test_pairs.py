"""A common interior moment drops out, a change of energy does not."""

from math import pi
from itertools import combinations
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond import (
    pairs as p,
)


def test_blind_interior_and_gain():
    for a, b in combinations(p.RADII, 2):
        for moment in (-17, 0, 350):
            for gain in (1, -1, 0.7):
                ha, hb = (pi * (gain - moment / r**2) for r in (a, b))
                np.testing.assert_allclose(p.ratio(a, b, ha, hb), gain)
    np.testing.assert_allclose(p.ratio(42, 126, 0, 8 / pi), 9 / pi**2)
    assert 9 / pi**2 < 0.913


def test_same_work():
    data = p.run()
    assert len(data["pairs"]) == 18
    for row in data["pairs"]:
        v = row["ratio"]
        assert 0.394 < v["activation"] < 0.614
        assert 0.585 < v["interval"] < 0.958
        assert row["shift"] < 0.00055
    for row in data["drift"]:
        assert row["minimum_absolute_error"] > 0.048
