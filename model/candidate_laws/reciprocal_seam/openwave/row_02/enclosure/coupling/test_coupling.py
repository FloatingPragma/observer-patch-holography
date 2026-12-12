"""Independent rate inversion, changes of orientation and absolute price controls."""

import json
import math
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.coupling import (
    read as r,
)

data = json.loads(r.OUT.read_bytes())


def test_replay():
    assert r.run() == data
    assert r.scale(data["calibration"], False) == sp.Rational(1, 108)
    assert [data[k]["work"] for k in ("booked", "before", "common_turn")] == [
        "1/12",
        "1/9",
        "1/12",
    ]
    assert [p["lower"] for p in data["prices"]] == ["0", "1/3"]


def test_hit_only_decoder():
    def phi(t):
        a, b = t["exchanged"]
        return math.atan2(1 - 2 * b, 1 - 2 * a)

    cal = data["calibration"]
    dphi = phi(cal["clocks"][0]) - phi(cal["clocks"][1])
    gain = -2 * float(r.R(cal["weighted"])) / dphi
    for name in ("booked", "before", "common_turn"):
        cost = 0
        for w, t in zip(data["coefficients"], data[name]["readings"], strict=True):

            def voltage(x):
                d = x["write"]
                return -(gain * phi(x) / d + d * (len(t["path"]) - 1)) / 2

            value = voltage(t["clocks"][0]) - voltage(t["clocks"][1])
            assert abs(value - float(t["mixed"])) < 1e-11
            cost += w * value / 36
        assert abs(cost - float(r.R(data[name]["work"]))) < 1e-11
    assert data["before"]["readings"][0] == data["booked"]["readings"][0]


def test_reversed_contacts():
    chart, *_ = r.setup()
    labels = r.p.START.copy()
    labels[6], labels[7] = labels[7], labels[6]
    e = r.p.G * sp.Matrix([r.N.Q[k] for k in labels])
    for path in r.PATHS:
        forward = r.clock(chart, labels, e, path)
        backward = r.clock(chart, labels, e, path[::-1])
        assert forward["phase"] == backward["phase"]
        assert forward["write"] == -backward["write"]
    # Every off-centre transposition gives zero static pairing with the star,
    # even with a path crossing the centre, by the endpoint identity.
    star = -chart.d[0, :].T
    assert star.dot(chart.vector([6, 0, 1, 2])) == 0
    assert star.dot(chart.vector([0, 1, 2, 8])) == -1


def test_static_projection_and_reciprocity():
    cases = data["reciprocal"]
    assert [x[0]["J"] for x in cases] == ["0", "-8/3", "-3/7", "3/7"]
    for j, c in enumerate(r.setup()[:2]):
        project = sp.eye(c.d.cols) - c.c * (c.c.T * c.c).inv() * c.c.T
        for case in cases[2 * j : 2 * j + 2]:
            for rec in case:

                def write(k, n):
                    return rec["writes"][n] * c.vector(list(map(c.sites.index, rec[k])))

                a, b = write("launch", 0), write("receiver", 1)
                val = (project * a).dot(project * b)
                assert val == r.R(rec["J"]) == -54 * r.R(rec["rate"])
                # Check elimination of all other frequencies, rather than
                # extrapolate from four samples without that condition.
                K = c.c * c.c.T
                eigen = 6 + j
                assert not any((K - eigen * sp.eye(K.rows)) * K * a) or not any(
                    (K - eigen * sp.eye(K.rows)) * K * b
                )
