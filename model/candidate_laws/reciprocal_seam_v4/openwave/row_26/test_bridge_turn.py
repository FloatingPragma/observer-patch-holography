"""Check complex conjugation, unchanged occupancies and a boundary control exactly."""

import json
from pathlib import Path

import sympy as sp

from . import bridge_turn as trial


def test_involution_and_replay():
    raw = json.loads(Path(trial.__file__).with_name("bridge_turn.json").read_bytes())
    assert trial.read() == raw
    eye = sp.eye(6)

    def odd(j):
        v = eye.col(j) - eye.col(j + 1)
        return v * v.T / 2

    a = eye - (1 + sp.I) * (odd(1) + odd(3))
    b = eye - (1 + sp.I) * (odd(0) + odd(2) + odd(4))
    local = sp.Matrix([[0, 1, -1 - 2 * sp.I], [1, 0, 0], [-1 + 2 * sp.I, 0, 0]])
    v = eye[:, :3]
    x = v[::-1, :]
    first = v * local * v.T
    matrices = dict(
        local=first,
        separate=first + x * local * x.T,
        reflected=(v + x) * local * (v + x).T,
    )
    for name, d in matrices.items():
        da = (a * d * a.H).expand()
        assert da == -d.conjugate()
        assert (b * da * b.H).expand().diagonal() == sp.zeros(1, 6)
        assert (da * odd(0)).trace() == 1
        assert (da * odd(2)).trace() == 0
        assert (d * odd(1)).trace() == 0
        if name == "reflected":
            assert odd(2) * d == sp.zeros(6) and odd(2) * da == sp.zeros(6)
    for record in raw["trials"]:
        step = record["count"]
        name, sign = record["trial"], record["sign"]
        z = [eye, a, b * a][step]
        rho = (eye + sp.ones(6)) / 12 + sign * matrices[name] / 72
        final = (z * rho * z.H).expand()
        assert final.diagonal() == sp.ones(1, 6) / 6
        reduced = final[:3, :3]
        odd_rate = sp.expand((sp.Rational(3, 4) - (reduced**2).trace()) / 2)
        if step < 2 or name == "reflected":
            assert odd_rate == sp.Rational(269, 864)
        else:
            assert odd_rate == sp.Rational(3233 - 12 * sign, 10368)
        assert record["copy_odd"] == round(float(odd_rate) * 1e10)
        assert record["presence"] == [round(1e10 / 6)] * 6
        assert record["adjacent"] == [
            round(float((odd(j) * final).trace().expand()) * 1e10) for j in range(5)
        ]
