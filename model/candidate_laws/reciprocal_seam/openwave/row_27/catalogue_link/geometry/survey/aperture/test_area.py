"""Independent first-step, calibrated temporal and two-contact checks."""

from fractions import Fraction as Q
import json
from math import sin, exp
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey.aperture import (
    read as r,
)


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_first_flight_and_receiver():
    p, writer, _, _ = r.channel.launch()
    C = r.survey.bridge.paths.r.incidence(p)
    # Use only the known face pairs of the outputs.
    y = [7, 10, 23]
    assert [(p["left"][j], p["right"][j]) for j in y] == [(1, 2), (1, 2), (2, 3)]
    weights = np.array([Q(6, k) for k in p["corners"]])
    H = (C[y] * weights) @ C.T
    D = np.column_stack([C[:, 0], writer])
    both = -H @ D / 9
    assert both.tolist() == [
        [Q(-5, 171), Q(1, 171)],
        [Q(-5, 171), Q(1, 171)],
        [Q(-14, 171), -Q(1, 171)],
    ]
    assert (both[1:] @ [1, 5]).tolist() == [0, -Q(1, 9)]

    def det(A):
        return A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]

    assert det(both[:2]) == 0 and det(both[1:]) == Q(1, 1539)
    assert det(-H[1:] @ D / 36) == Q(1, 16 * 1539)
    reply = -H[1:, 7] / 9
    assert reply.tolist() == [-Q(20, 171), Q(1, 171)]
    held = np.array([1, 20], dtype=object)
    assert (held @ both[1:]).tolist() == [-Q(5, 3), -Q(1, 9)]
    assert held @ reply == 0
    assert held @ (reply + [0, Q(1, 10**8)]) == Q(20, 10**8)
    # One arbitrary continuation. The ratio coefficient is independent
    # of both common coefficients.
    direct = both[1:]
    first = np.array([[1, 2], [-5, 6]], dtype=object)
    second = np.array([[3, 4], [7, -1]], dtype=object)

    def lag2(t):
        return (
            det(first)
            + det(np.column_stack([direct[:, 0], t[:, 1]]))
            + det(np.column_stack([t[:, 0], direct[:, 1]]))
        )

    for j, k in ((Q(-4, 5), Q(11, 37)), (Q(3), Q(1, 5)), (Q(0), Q(0))):
        inc = np.outer(reply, [j, k])
        change = lag2(second + inc) - lag2(second)
        assert change == det(direct) * (j - 15 * k)
        assert (
            lag2(second + inc + np.array([[0, 0], [0, 1]], dtype=object)) - lag2(second)
            != change
        )
    # A second application of the exit formula with a fixed blank.
    x = json.loads((r.HERE / "readings.json").read_bytes())
    for variance in (4, 6, 8, 10):
        visibility = exp(-variance / 5832)
        alpha = visibility * sin(5 / 11016) * sin(1 / 324)
        phase = np.array(both[0], float) / 54
        assert abs(phase @ [1, 5]) < 1e-18
        z = -alpha * np.sin(phase)
        lo, hi = x["determinant_ratio_lag_two"]
        assert lo < z[0] - 15 * z[1] < hi


def test_covariance_of_joint_outcomes():
    # Sum complete labels rather than using the derivative identity.
    # These blank examples are algebraic controls, not claimed completions.
    def covariance(t, eps, base):
        raw = [(1 - eps, np.array([0, 0], dtype=object))]
        for z, v, sign in zip((107, 102, 97), (174, 204, 234), (-1, 0, 1), strict=True):
            mu = np.array([Q(z, 204), Q(v, 204)], dtype=object)
            raw.extend(
                [
                    (eps * (Q(1, 6) - sign * t), mu),
                    (eps * (Q(1, 12) + sign * t / 2), mu),
                    (eps * (Q(1, 12) + sign * t / 2), mu - Q(1, 3)),
                ]
            )
        mean = sum(q * x for q, x in raw)
        return base + sum(q * np.outer(x - mean, x - mean) for q, x in raw)

    def det(x):
        return x[0, 0] * x[1, 1] - x[1, 0] * x[0, 1]

    t = Q(1, 20)
    work = Q(25, 1224)
    for eps in (Q(1), Q(1, 1024)):
        for u in (-1, 0, 1):
            base = np.array([[5, u], [u, 6]], dtype=object)
            a, b = [covariance(t * s, eps, base) for s in (1, -1)]
            assert det(a) < det(b)
            delta = (a - b) / (2 * t * eps)
            assert delta.tolist() == [
                [Q(5, 306), -Q(25, 612)],
                [-Q(25, 612), -Q(5, 51)],
            ]
            assert det(delta) < 0
            avg = (a + b) / 2
            gain = avg[1, 1] - 6 * avg[0, 0] + 5 * avg[0, 1]
            assert Q(5, 4) * (det(a) - det(b)) / (2 * t * eps * gain) == work
            T = np.array([[4, -1], [2, 3]], dtype=object)
            assert det(T @ a @ T.T) == det(T) ** 2 * det(a)
