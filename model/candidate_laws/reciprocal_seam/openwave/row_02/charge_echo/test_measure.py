"""Independent joint-pointer and untruncated oscillator checks."""

import cmath
import json
from math import acos, sqrt

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.charge_echo import (
    measure as m,
)
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

DATA = json.loads(m.OUT.read_text())


def test_replay_and_return():
    assert m.run() == DATA
    # On this contact the exact radiation overlap has one frequency.
    turn = acos(11 / 18)
    population = (1 / 14) / (sqrt(203) / 6)
    for case in DATA["cases"]:
        sign = -1 if case["exchange_pair"] else 1
        for n, hit in enumerate(case["c1_return"], 1):
            z = cmath.exp(1j * n / 36 + population * (cmath.exp(-1j * n * turn) - 1))
            assert abs(hit - (1 + sign * z.real) / 2) < 2e-13


def joint_read(launch, evolution):
    # Independent E17 shift on |A>, |H> times all eight pointer positions.
    W = sp.zeros(16)
    for k, charge in enumerate((-3, 0)):
        for j in range(8):
            W[8 * k + (j + charge) % 8, 8 * k + j] = 1
    u = sp.ones(8, 1) / sp.sqrt(8)
    v = sp.Matrix([1, -sp.I, -1, sp.I] * 2) / sp.sqrt(8)
    ket = sp.kronecker_product(launch, (u + v) / sp.sqrt(2))
    final = W.T * sp.kronecker_product(evolution, sp.eye(8)) * W * ket
    rates = []
    for basis in (u + v, u + sp.I * v):
        amp = sp.kronecker_product(sp.eye(2), basis.H / sp.sqrt(2)) * final
        rates.append(sp.simplify((amp.H * amp)[0]))
    return rates


def test_recoil_control():
    a, h = sp.eye(2).columnspace()
    for active, evolution in enumerate((sp.eye(2), sp.Matrix([[0, 1], [1, 0]]))):
        for d, start in (("0", a), ("3", h)):
            assert (
                list(map(str, joint_read(start, evolution)))
                == DATA["cases"][active]["pointer_XY_by_opening_thirds"][d]
            )
    # Planted mobile line with phase pi/3 and weight one half.
    plus, minus = (a + h) / sp.sqrt(2), (a - h) / sp.sqrt(2)
    U = plus * plus.T + (1 - sp.I * sp.sqrt(3)) / 2 * minus * minus.T
    assert joint_read(plus, U) == [
        sp.Rational(7, 8),
        sp.Rational(1, 2) - sp.sqrt(3) / 8,
    ]


def test_facing_ports():
    # Neither signed single pulse is diagonal on the charged weak basis.
    frame = oriented_cell_frames()[1]
    p, q = (DATA["contact"][k][2] for k in ("source", "peer"))
    assert (p, q) == (0, 3) and frame[:, p] == -frame[:, q]
    x, y, z = frame[:, p]
    loss = (x * x + y * y) / (x * x + y * y + z * z) * sp.sin(sp.pi / 12) ** 2
    assert 0 < loss < 1
