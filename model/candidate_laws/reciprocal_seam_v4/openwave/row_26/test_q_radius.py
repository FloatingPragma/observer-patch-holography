"""Rebuild the signed slope from independent boundary currents and test the bound."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import cos, cosh, log, pi, sin, sinh, sqrt

import pytest

from . import q_radius as qr


def test_sender_measurements_and_boundary_balance():
    q = qr.q
    p, h, panel, ids = q.apparatus()
    g = p.chart
    digest, s, _, v, profile = qr.survey()
    assert digest == json.loads(q.OUT.read_bytes())["manifest"]
    assert s == 3 and profile[s] == 52
    net = [F()] * len(g.area)
    for sign, i in zip((-1, 1, 1, -1), ids, strict=True):
        initial = (q.sharp(h, panel, i, False), [F()] * len(g.area))
        final = q.fb.step(g, initial)
        for edge, j in q.perimeter(g, s):
            sent = F(sign * 81, 2) * q.fb.outward(edge, s, j, initial, final)
            net[j] += sent
            net[s] -= sent
    assert net == profile
    assert v == {
        j: F(sum(k == j for _, k in q.perimeter(g, s)), 9 * g.area[s]) for j in v
    }
    assert sum(profile[i] ** 2 / vi for i, vi in v.items()) == 30528
    assert sum(v.values()) == F(5, 9)


def test_cost_and_replay():
    d = qr.report()
    got = json.loads(qr.OUT.read_bytes())
    fresh = json.loads(json.dumps(d, default=str))
    for k in set(got) - {"at_unit_action"}:
        assert got[k] == fresh[k]
    a = d["at_unit_action"]
    for k, b in a.items():
        if k != "optical_source":
            assert got["at_unit_action"][k] == pytest.approx(b, abs=1e-11, rel=0)
        else:
            for dim in (2, 3):
                info = b[str(dim)]
                assert got["at_unit_action"][k][str(dim)] == pytest.approx(
                    info, abs=1e-11, rel=0
                )
                assert info["maximum_slope_nats"] < 0.308 < log(2)
                assert info["maximum_slope_nats"] * info[
                    "required_action_factor_at_least"
                ] == pytest.approx(log(2))
    assert a["required_weighted_square_at_least"] > 30.5
    assert a["extra_rms_over_cN_for_orthogonal_lift_at_least"] > 6.90
    assert a["required_maximum_range_over_cN_at_least"] > 12.06
    assert a["flat_radius_over_cN_at_least"] > 29.24


def test_diamonds_and_a_nonlocal_control():
    # Use proper radial distances, including points outside a ball.
    for a in (0.1, 1, pi / 2):
        for f in (
            lambda r, a=a: max(0, (a * a - r * r) / (2 * a)),
            lambda r, a=a: (cos(min(r, a)) - cos(a)) / sin(a),
            lambda r, a=a: (cosh(a) - cosh(min(r, a))) / sinh(a),
        ):
            vals = [f(a * i / 100) for i in range(120)]
            assert max(abs(x - y) for x, y in pairwise(vals)) <= a / 100 + 1e-14
    _, s, _, v, m = qr.survey()
    # Put gains at the centre and losses on the rim. Match the observed
    # entropy by construction, at the expense of the local optical trace.
    r = 8748 * log(2) / (pi * 66)
    x = [0 if c >= 0 else r for c in m]
    slope = (
        sum(c * (r * r - d * d) / (2 * r) for c, d in zip(m, x, strict=True))
        * 2
        * pi
        / 8748
    )
    assert slope == pytest.approx(log(2))
    assert sum(v[i] * (x[i] - x[s]) ** 2 for i in v) > 30.5
    assert sqrt(6 * 30528) * 2 * pi / 8748 < 0.308
