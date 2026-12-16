"""Independent reconstruction of the new profile from launch curls and link data."""

import json
from fractions import Fraction as F
from math import log, pi, sqrt

import pytest

from ..row_27 import q_cone
from . import q_joint as joint
from . import q_radius


def test_paired_observers_and_slope_reconstruction():
    data = json.loads(joint.OUT.read_bytes())
    got = joint.report()
    for key, value in data.items():
        if key.startswith("minimum"):
            assert got[key] == pytest.approx(value, abs=1e-12, rel=0)
        else:
            assert json.loads(json.dumps(got[key], default=str)) == value
    q = json.loads(q_radius.OUT.read_bytes())
    p, _h, s, _ = q_radius.q.apparatus()
    g = p.chart

    # At launch AB and CD are the only differing links, with covariance slope 8.
    # The electric square and mixed term cancel in the price of the increment
    # after summing. Locally use the actual two face curls and constitutive step.
    def coeffs(edge, f):
        return F(
            int(edge[::-1] in g.boundary[f]) - int(edge in g.boundary[f]), 9 * g.area[f]
        )

    def change(edge, d):
        return coeffs(edge, g.index[d]) - coeffs(edge, g.index[d[::-1]])

    ab, cd = s.edges[1:]
    rows = data["face_slope_at_1_and_difference_times_8748"]
    assert set(rows) == set(q["slope_times_8748"])
    for key, (m, n) in rows.items():
        f = int(key)
        assert m == q["slope_times_8748"][key]
        ca, cb = coeffs(ab, f), coeffs(cd, f)
        extra = 18 * g.area[f] * ca * cb
        for d in g.boundary[f]:
            da, db = change(ab, d), change(cd, d)
            extra += da * db - ca * db - cb * da
        assert 8 * 81 * extra == int(n) > 0


def test_both_polarities_and_trace_budgets():
    data = json.loads(joint.OUT.read_bytes())
    costs = data["minimum_max_error_nats_at_unit_transfer"]
    assert costs["three_dimensional_trace"] > 0.38575
    assert costs["two_dimensional_trace"] > 0.44216
    assert costs["localized_pair_bound"] > 0.54662
    q = json.loads(q_radius.OUT.read_bytes())
    c = json.loads(q_cone.OUT.read_bytes())
    dual = F(q["sum_m2_over_v"])
    for budget in (sqrt(6 * dual), sqrt(4 * dual), F(c["transport_cost"])):
        bound = 2 * pi * budget / 8748
        # Best uncorrected slopes of opposite signs. Positive and negative
        # corrections can help opposite arms, including very large ones.
        for a in (0, 0.3, 1):
            for beta in (-100, -1, 0, 1, 100):
                u = a * bound + beta * 2
                w = -a * bound + beta * 3
                assert max(abs(u - log(2)), abs(w + log(2))) >= log(2) - bound - 1e-14
