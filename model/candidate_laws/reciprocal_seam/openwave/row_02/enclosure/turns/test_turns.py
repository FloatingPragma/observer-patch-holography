"""Independent port geometry and time-ordered paths, including every electric link."""

import cmath
from fractions import Fraction as F
import json
import math

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.turns import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())
U, L = m.U, m.L


def test_chart_and_visibility():
    # Chart 30 pulls ports (1,3,6) back to (2,0,7) in the weak frame.
    maps = json.loads((m.COUPLED / "table-contract.json").read_bytes())[
        "chart_action_order"
    ]
    assert [maps[30].index(p) for p in (1, 3, 6)] == [2, 0, 7]
    r = (sp.sqrt(5) - 1) / 2
    a, b, c = [
        sp.Matrix(v) / sp.sqrt(1 + r * r) for v in ((-1, r, 0), (0, 1, -r), (-1, -r, 0))
    ]
    s = sp.sin(sp.pi / 12)
    t = sp.cos(sp.pi / 12)

    def port(v):
        x, y, z = v
        sigma = sp.Matrix([[z, x - sp.I * y], [x + sp.I * y, -z]])
        return np.array(
            (sp.exp(-sp.I * sp.pi / 12) * (t * sp.eye(2) - sp.I * s * sigma)).evalf(),
            complex,
        )

    first, second = m.bookings()
    np.testing.assert_allclose(first, port(b) @ port(a), rtol=0, atol=3e-14)
    np.testing.assert_allclose(second, np.array([port(c), port(a)]), rtol=0, atol=3e-14)
    assert np.linalg.norm(port(c) @ first - first @ port(c)) > 0.05
    v = s * t * (a + b) + s * s * b.cross(a)
    p = v[0] ** 2 + v[1] ** 2
    q = s**2
    visibility = 2 * sp.sqrt((1 - p) * (1 - q) * p * q) / ((1 - p) * (1 - q) + p * q)
    assert abs(float(p) - DATA["first_upper"]) < 1e-13
    np.testing.assert_allclose(
        DATA["visibility"], float(visibility), rtol=0, atol=1e-13
    )


def path(middle, final, closed, a):
    x, y, z = 0, 1, 2
    stocks = [L, 1, U, 1, 1]
    initial = {(x, y): -1, (x, 3): -1, (x, 4): -1, (y, z): 0}
    field = ElectricField(initial, initial)

    def exchange(i, j):
        t = swap_term(stocks[i], stocks[j], field.read(i, j))
        stocks[i], stocks[j] = t.left, t.right
        field.apply_term(i, j, t)

    def visit(goal):
        exchange(x, y)
        assert field.read(x, y) == 3
        if closed:
            assert {stocks[y], stocks[z]} == {U, L}
            if stocks[y] != goal:
                exchange(y, z)
        else:
            stocks[y] = goal
        exchange(x, y)

    def cost():
        work = F(sum(field.read(*e) ** 2 for e in initial), 36)
        return work + sum(F(1, 12) + a * m.Q[k] for k in stocks)

    before = cost()
    visit(middle)
    field.step()
    divergence = field.divergence()
    missing = {
        j: divergence[j] - m.Q[k]
        for j, k in enumerate(stocks)
        if divergence[j] != m.Q[k]
    }
    assert missing == ({y: -3} if middle == U and not closed else {})
    gap = cost() - before
    visit(final)
    return gap, (tuple(stocks), tuple(field.read(*e) for e in initial))


def test_all_paths_and_both_signs():
    assert m.run(DATA["source"]) == DATA
    first, analyzers = m.bookings()
    for kind, design in DATA["readings"].items():
        for key, case in design["cases"].items():
            a = F(key)
            for n, want in enumerate(case["returns"]):
                for j, gate in enumerate(analyzers):
                    totals = []
                    for final in (U, L):
                        amplitudes = {}
                        for k in (U, L):
                            gap, state = path(k, final, kind == "paired", a)
                            if kind == "compensating_drive" and k == U:
                                gap -= 3 * a
                            amp = (
                                gate[final - U, k - U]
                                * first[k - U, 1]
                                * cmath.exp(-1j * n * float(gap) / 3)
                            )
                            amplitudes[state] = amplitudes.get(state, 0) + amp
                        assert len(amplitudes) == 1
                        totals.append(sum(abs(x) ** 2 for x in amplitudes.values()))
                    assert abs(sum(totals) - 1) < 1e-13
                    assert abs(totals[1] - want[j]) < 1e-13
    drive = DATA["readings"]["drive_only"]["cases"]
    assert abs(drive["1/36"]["returns"][1][0] - drive["-1/12"]["returns"][1][0]) > 0.02
    for key in ("paired", "compensating_drive"):
        a, b = DATA["readings"][key]["cases"].values()
        assert a["returns"] == b["returns"]


def test_paired_gate_and_flag_programs():
    # The symmetric coin words use the strict signs + for UL and − for LU.
    bright = sp.Matrix([1, -1]) / sp.sqrt(2)
    proj = bright * bright.T
    gate = -proj - sp.I * (sp.eye(2) - proj)
    np.testing.assert_allclose(
        m.balanced_splitter(), np.array(gate, complex), atol=1e-13, rtol=0
    )
    assert (gate * sp.diag(1, -1) * gate.conjugate().T).applyfunc(
        sp.expand
    ) == sp.Matrix([[0, -sp.I], [sp.I, 0]])
    first, seconds = m.bookings()
    for k, target in zip((38, 13, 3), (first, *seconds), strict=True):
        a, b, d = DATA["supplied_flag_angles"][str(k)]
        ry = np.array(
            [[math.cos(b / 2), -math.sin(b / 2)], [math.sin(b / 2), math.cos(b / 2)]]
        )

        def rz(theta):
            return np.diag([cmath.exp(-0.5j * theta), cmath.exp(0.5j * theta)])

        got = rz(a) @ ry @ rz(d)
        assert abs(abs(np.trace(got.conj().T @ target)) - 2) < 1e-13
