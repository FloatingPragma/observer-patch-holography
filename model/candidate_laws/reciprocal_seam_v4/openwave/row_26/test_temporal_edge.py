"""Parity recovery from matched names and exact adversarial preparation."""

from fractions import Fraction as F
from math import log
import json
import numpy as np
import sympy as s
from . import temporal_edge as t
from . import joint_answers as j


def test_record_and_blind_calibration():
    data = t.report()
    assert json.loads(t.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    assert t.calibrate() == F(1, 8)
    for i, row in enumerate(data["comparisons"]):
        a, b, c = [row[k] for k in ("ordinary", "hidden", "replace_I")]
        assert a["match"] == b["match"] == F(65 - i, 192)
        assert a["estimate"] == F(i + 3, 12)
        assert b["active_odd"] == c["active_odd"] == c["estimate"] == t.J
        assert b["second_pair_odds"] == [t.J] * 3
        assert b["after_GI"] == a["after_GI"]
        assert row["ordinary_edge_change_in_log_two"] == F(1 - i, 12)
        assert t.trial_tag(t.hidden(row["hidden_p"])) == F(1, 8)


def test_basis_measurement_and_pulled_effect():
    # Exact four-basis equal-name effect using the complex cube roots of unity.
    w = (-1 + s.sqrt(3) * s.I) / 2
    avg = s.diag(1, 0, 0, 0, 1, 0, 0, 0, 1)
    for i in range(3):
        for b in range(3):
            u = s.Matrix([w ** ((i * r + b * r * r) % 3) for r in range(3)])
            proj = (u * u.H / 3).expand()
            avg += s.kronecker_product(proj, proj)
    eye = s.eye(9)
    swap = s.Matrix(
        np.eye(9, dtype=int).reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9).tolist()
    )
    assert avg.expand() == eye + swap
    # Heisenberg pullback of the H test through a fresh exchange.
    V = (eye + s.I * swap) / (1 + s.I)
    for i in range(3):
        for j0 in range(3):
            q = s.zeros(3)
            q[i, j0] = 1
            for arr in ((q, s.eye(3)), (s.eye(3), q)):
                effect = (V.H * s.kronecker_product(*arr) * V).expand()
                back = sum((effect[r::3, r::3] for r in range(3)), s.zeros(3)) / 3
                assert back == q / 2 + s.eye(3) * q.trace() / 6
    # The three transfers preserve the scalar and divide the remainder by 8.
    pulled = eye / 3 + ((avg / 4).expand() - eye / 3) / 8
    assert (V.H * pulled * V).expand() == eye / 3 - ((eye - swap) / 2 - eye / 3) / 16


def test_all_three_pairs_obscure_the_difference():
    def exchange(i, j):
        return s.Matrix(
            np.eye(27, dtype=int)
            .reshape((3,) * 6)
            .swapaxes(i, j)
            .reshape(27, 27)
            .tolist()
        )

    eye = s.eye(27)
    x, y, z = exchange(0, 1), exchange(0, 2), exchange(1, 2)

    def move(swap, tangent):
        u = (eye + s.I * swap) / (1 + s.I)
        return (u * tangent * u.H).expand()

    def drop(op, index):
        raw = np.array(op.tolist(), dtype=object).reshape((3,) * 6)
        return s.Matrix(raw.trace(axis1=index, axis2=index + 3).reshape(9, 9).tolist())

    # The 2:1 ratio of the initial correlations leaves equal opposite strengths after DG.
    q = move(x, y - z)
    assert q == s.I * (x * y - y * x)
    assert all(drop(q, index) == s.zeros(9) for index in range(3))
    assert move(y, q) == x - z
    assert drop(move(y, q), 2) == 3 * s.Matrix(
        np.eye(9, dtype=int).reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9).tolist()
    ) - s.eye(9)
    # Trace all 81 matrix units through the polarized detector with fresh I.
    for a in range(9):
        for b in range(9):
            f = s.zeros(9)
            f[a, b] = 1
            source = s.kronecker_product(f, s.eye(3) / 3)
            assert (
                drop(move(y, source), 2)
                == f / 2
                + s.kronecker_product(
                    s.eye(3),
                    sum(
                        (f[3 * k : 3 * k + 3, 3 * k : 3 * k + 3] for k in range(3)),
                        s.zeros(3),
                    ),
                )
                / 6
            )


def test_orientation_and_score_controls():
    same = sum(np.kron(j.ray(v), j.ray(v)) for basis in j.bases() for v in basis) / 4
    fixed = np.diag([1, 0, 0, 0, 1, 0, 0, 0, 1])
    for k, expected in ((0, 5 / 16), (1, 11 / 32)):
        v, w = np.eye(3)[:2]
        if k:
            v, w = (v + w) / np.sqrt(2), (v - w) / np.sqrt(2)
        gh = np.kron((j.ray(v) + j.BASE) / 2, j.ray(w))
        # GH preserves both equal-name observables.
        assert abs(1 / 3 + (np.trace(fixed @ gh) - 1 / 3) / 8 - expected) < 2e-14
        assert abs(1 / 3 + (np.trace(same @ gh) - 1 / 3) / 8 - 21 / 64) < 2e-14

    def h(x):
        return -x * log(x) - (1 - x) * log(1 - x)

    for v in (0.25, 1 / 3, 5 / 12):
        m = 1 / 3 - (v - 1 / 3) / 16
        score = -m * log(1 / 3) - (1 - m) * log(2 / 3)
        assert abs(16 * (score - h(1 / 3)) + (v - 1 / 3) * log(2)) < 3e-15
        if v != 1 / 3:
            assert h(v) + 16 * (h(m) - h(1 / 3)) < h(1 / 3)
