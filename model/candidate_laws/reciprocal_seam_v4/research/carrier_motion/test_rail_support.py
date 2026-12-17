"""Check the support inequality with the two independent frame factorizations."""

import json
from fractions import Fraction as F
from math import log, pi

import numpy as np
import pytest

from . import rail_support as rs
from .rail_motion import LABELS, read


def test_profile_and_demands():
    r = read("rail_support")
    actual = json.loads(json.dumps(rs.make()))
    for key in [
        "numerators",
        "support_vertices",
        "coupling",
        "max_pair_distance_upper_millionths",
        "demand_lower",
        "transport_upper",
    ]:
        assert r[key] == actual[key]
    need = 8748 * log(2) / (2 * pi)
    assert 965.059 < float(F(r["demand_lower"])) < need
    assert r["minimum_step_over_cN"] > 3.7959
    assert r["common_extra_radius_if_unit_step"] > 5.385
    assert r["extra_distance_only_face_12_if_unit_step"] > 177.7


@pytest.mark.parametrize("panel", ["P", "Q"])
def test_coupling(panel):
    r = read("rail_support")
    frame = np.array(read("rail_stream")["panels"][panel]["positions"])
    d = np.linalg.norm(frame[None] - frame[:, None], axis=2)
    amounts = r["numerators"]
    vertices = {
        k: [LABELS.index(i) for i in x or LABELS]
        for k, x in r["support_vertices"].items()
    }
    received = np.zeros(2, int)
    value = 0
    for i, row in r["coupling"].items():
        assert sum(row) == amounts[i]
        received += row
        for j, weight in enumerate(row):
            pairs = d[np.ix_(vertices[i], vertices[str(j)])]
            upper = r["max_pair_distance_upper_millionths"][i][j] / 10**6
            assert pairs.max() <= upper + 1.0e-12
            value += weight * upper
    assert list(received) == [32, 34]
    assert abs(value - float(F(r["transport_upper"]))) < 1.0e-10
    assert value < 254.234
