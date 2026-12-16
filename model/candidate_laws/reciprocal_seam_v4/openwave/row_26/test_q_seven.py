"""Check the pulse normalization, extremal histories, alias and held discrimination."""

import json
from fractions import Fraction as F
from math import acos, pi, sin

import numpy as np

from . import q_seven as q


def test_no_phase_electric_control():
    p, h, s, ids = q.q.apparatus()
    edge = s.edges[1]

    def run(i):
        e = q.q.sharp(h, s, ids[i], False)
        z = [F()] * len(p.chart.area)
        y = [e[edge]]
        for _ in range(8):
            e, z = q.q.fb.step(p.chart, (e, z))
            y.append(e[edge])
        return y

    # BD-AD is four units of AB. The first difference forms a magnetic impulse.
    v = [(b - a) / 4 for a, b in zip(run(0), run(2), strict=True)]
    assert v[0] == 1
    k = q.readings()[-1]
    assert [54 * (v[j] - v[j + 1]) for j in range(8)] == k
    assert k[:3] == [9, F(35, 3), F(175, 27)]


def test_sharp_cost_and_held_eighth():
    actual = q.report()
    assert json.loads(q.OUT.read_text()) == json.loads(json.dumps(actual, default=str))
    a, b = actual["seven"], actual["eight"]
    assert a["cost"] == 1024930373879732 and b["cost"] == 1024930375313582
    assert F(a["limiting_next"]) - actual["K"][7] == F(
        1889098678813943, 7041933002357064000
    )
    assert (a["gain"] + 1) / q.UNIT < 2.728 and (b["gain"] + 1) / q.UNIT < 2.86
    for data in (a, b, actual["nine"]):
        # Rebuild the sine moments independently, including the zero-frequency limit.
        offset = len(data["masses"]) - len(data["positive_nodes"])
        theta = [acos(1 - z / (2 * q.UNIT)) for z in data["positive_nodes"]]
        lengths = [
            v / (q.UNIT * sin(t))
            for t, v in zip(theta, data["masses"][offset:], strict=True)
        ]
        zero = offset * data["masses"][0] / q.UNIT

        n = len(data["moments"])
        ref = [*actual["K"], actual["ninth"]][:n]
        if n < 9:
            ref.append(F(data["limiting_next"]))
        ref = list(map(float, ref))

        def rebuild(phases, zero=zero, lengths=lengths, expected=ref):
            return [
                zero * j
                + sum(u * sin(j * t) for u, t in zip(lengths, phases, strict=True))
                for j in range(1, len(expected) + 1)
            ]

        for turns in (0, 1):
            alias = [t + turns * 2 * pi for t in theta]
            np.testing.assert_allclose(rebuild(alias), ref, atol=3e-12, rtol=0)
            cost = zero + sum(t * u for t, u in zip(alias, lengths, strict=True))
            if turns:
                assert cost > 60
            else:
                assert abs(cost - data["cost"] / q.UNIT) < 1e-12


def test_exclude_all_four_node_histories():
    k = q.readings()[-1]
    held = q.ninth()
    pred = F(q.certificate(k)["limiting_next"])
    assert held - pred == F(89262329022618700751, 2344810944055003922592000)
    # Independent rational determinant in the Chebyshev basis.
    D = [*k, held]

    def determinant(last):
        v = [*k, last]
        m = [
            [sum(v[i + j - 2 * t] for t in range(min(i, j) + 1)) for j in range(5)]
            for i in range(5)
        ]
        return q.fmpq_mat(
            [[q.fmpq(x.numerator, x.denominator) for x in row] for row in m]
        ).det()

    assert determinant(pred) == 0 and determinant(held) > 0
    assert q.certificate(D)["cost"] == 1024930375368561
    assert q.stability(D) == [F("9.04458e-10"), F("9.04460e-10")]
