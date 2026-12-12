"""Read the published counters and exercise the volume and clock assumptions."""

from fractions import Fraction as F
from math import isclose, log, sqrt
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.measure import (
    PITCH,
    bounds,
    obstruction,
)

STARS = json.loads(Path(__file__).with_name("readings.json").read_bytes())["stars"]


@pytest.mark.parametrize("star", STARS)
def test_sharp_and_light(star):
    for j, row in enumerate(star["rows"]):
        assert row["order"][0] == star["order"][j]
        for i, arm in enumerate(row["arms"]):
            pulse = arm["pulse"]
            assert pulse["sides"] == 1 and arm["closed"] == star["order"][i]
            reading = F(sum(x[0] for x in pulse["counters"]), 10**8).limit_denominator(
                9 * 320
            )
            units = F(abs(star["pilot"]["units"]), 18) / reading
            assert units == arm["area_units"] == 1 + (i != j)
            assert arm["words"] == 7 ** int(units)
            assert F(arm["regional_energy"]) == F(2629, 168) + F(965, 84) * (i == j)


@pytest.mark.parametrize("star", STARS)
def test_unknown_volume(star):
    areas = np.array(
        [[float(a["area_units"]) for a in r["arms"]] for r in star["rows"]]
    )
    for v in ([2, 5, 9], [1, 1, 1], [0, 3, 3]):
        x = np.cross(v, [1, 1, 1])
        if not np.any(x):
            x = np.array([0, 1, -1])
        assert np.dot(x, v) == x.sum() == 0
        for j, row in enumerate(star["rows"]):
            p = np.array([a["words"] for a in row["arms"]]) / 105
            entropy_rate = -np.dot(x, np.log(p))
            assert isclose(entropy_rate, x[j] * log(7), abs_tol=1e-12)
        assert np.max(abs(x + areas @ x)) < 1e-12
        assert np.max(abs(x + 3 * x.sum())) > 0


def test_independent_determinant():
    for star in STARS:
        squares = [[F(a) for a in r] for r in star["squares"]]
        assert bounds(squares) == star["certificate"]
        a = np.array(
            [
                [sqrt(F(r["optical_square"])) for r in row["arms"]]
                for row in star["rows"]
            ]
        )
        if star["home"] == 59:
            delta = a[0, 1] - a[0, 0]
            assert np.max(abs((a + delta * np.eye(3)) @ np.array([1, 3, -4]))) < 1e-12
            continue
        v = np.cross(a.sum(axis=0), [1, 1, 1])
        assert abs(v[0]) > 6 / PITCH
        lo, hi = map(F, star["certificate"]["minor_bounds"])
        assert 1.13 < lo < np.cross(v, a @ v)[2] < hi < 1.14
        # A nonconstant lapse and a different volume can escape the exclusion.
        small, large = np.sqrt(np.array(squares, dtype=float)).T
        k = sqrt(27) / (large - small)
        w = k * large
        x = np.cross(w, [1, 1, 1])
        assert np.linalg.norm(x) > 0.5
        assert np.linalg.norm((a * k) @ x + sqrt(27) * x) < 1e-11
        assert obstruction([1, 1, 1], [2, 2, 2])[2] == 0
