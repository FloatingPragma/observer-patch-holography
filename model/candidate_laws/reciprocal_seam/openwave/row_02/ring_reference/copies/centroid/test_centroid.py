"""Check the Collider outputs by electric.py and by the independent one-face recurrence."""

from fractions import Fraction as F
from hashlib import sha256
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference.copies.centroid import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())
TRACE = DATA["oriented_electric_means"]
G = sp.Matrix([1, -2, -1, 0, 1, 1])
ONES = sp.ones(6, 1)


def test_contacts_and_records():
    assert sha256(m.copies.OUT.read_bytes()).hexdigest() == DATA["copies_sha256"]
    assert DATA["faces"] == m.FACES and DATA["settings"] == m.SETTINGS
    assert m.analyse(TRACE).items() <= DATA.items()
    edges = [list(zip(f, f[1:] + f[:1], strict=True)) for f in m.FACES]
    for left, right in m.SETTINGS:
        shifts = [left or 0, right or 0]
        cycle = [e[i:] + e[:i] for i, e in zip(shifts, edges, strict=True)]
        gradient = [F(v, 2) for v in (-3, -3, -1, 1, 3, 3)]
        opening = {e: x for w in cycle for e, x in zip(w, gradient, strict=True)}
        for a in ("0", "1") if left is not None else ("0",):
            for b in ("0", "1") if right is not None else ("0",):
                field = ElectricField(
                    list(opening) + [m.copies.BRIDGE], opening, faces=m.FACES
                )
                for w, bit, slot in zip(cycle, (a, b), (left, right), strict=True):
                    if slot is not None:
                        terms = [
                            t
                            for t in repair_terms(6, 0, gradient[0])
                            if t.flux - t.prior_flux == int(bit) * 3
                        ]
                        assert sum(abs(complex(t.amplitude)) ** 2 for t in terms) == 0.5
                        field.apply_term(*w[0], terms[0])
                for n in range(4):
                    assert field.read(*m.copies.BRIDGE) == 0
                    for w, bit in zip(cycle, (a, b), strict=True):
                        assert [str(field.read(*e)) for e in w] == TRACE[bit][n]
                    field.step()


def test_rotating_mode_and_curvatures():
    # Evolution of centered circulation and B. No inversion of the 12 by 12 minor here.
    mode = sp.Matrix([sp.Rational(1, 2), 0])
    step = sp.Matrix([[2, 0], [0, 2]]) / 3
    step[0, 1], step[1, 0] = sp.Rational(5, 18), -2
    lead = []
    for row in TRACE["1"]:
        w, b = mode
        assert sp.Matrix(row) == G + (w + b / 6) * ONES
        assert 6 * w * w + 5 * b * b / 6 == sp.Rational(3, 2)
        lead.append([2 * (w + b / 6), -b / 3])
        mode = step * mode
    # Varying the contact isolates all five zero-sum spatial contrasts of
    # both linear terms. The two remaining mean contrasts come from the uniform mode.
    diff = sp.Matrix([[1, -2, 1, 0], [0, 1, -2, 1]])
    assert (diff * sp.Matrix(lead)).det() != 0
    rotations = sp.Matrix(6, 6, lambda i, j: G[(j - i) % 6])
    assert rotations.rank() == 5 and rotations * ONES == sp.zeros(6, 1)
    _, a = m.response(TRACE)
    assert (a[:2, :6] * ONES).row_join(a[:2, 6:12] * ONES).det() != 0
    assert a.nullspace() == [sp.ones(13, 1)]
    assert sp.Matrix(DATA["curvature_by_rotation"])[0, 0] == sp.Rational(5, 216)


def test_noncollinear_face_redistribution():
    # Oblique polygon in two coordinates. Each incident difference stays at its owner.
    xy = sp.Matrix([[0, 0], [2, 0], [3, 2], [2, 4], [0, 3], [-1, 1]])
    center = (ONES.T * xy) / 6
    mid = sp.Matrix(6, 6, lambda i, j: sp.Rational(int(j in (i, (i + 1) % 6)), 2))
    _, a = m.response(TRACE)
    local = a * sp.Matrix.vstack(mid, mid, ONES.T / 6)
    assert local.rank() == 4 and local * sp.Matrix([0, 1, 0, 1, 0, 1]) == sp.zeros(
        12, 1
    )
    assert (local * xy).rank() == 2
    for i in range(6):
        for trace in TRACE.values():
            moments = []
            b = sp.Integer(0)
            for row in trace:
                e = sp.Matrix([row[(j - i) % 6] for j in range(6)])
                t = e - b * ONES / 6
                vertex = sp.Matrix([(t[j] - t[(j - 1) % 6]) ** 2 / 4 for j in range(6)])
                face = (
                    sum((t[j] + t[(j - 1) % 6]) ** 2 / 4 for j in range(6))
                    + 5 * b * b / 6
                )
                assert face >= 0 and sum(vertex) + face == sp.Rational(19, 2)
                moments.append(vertex.T * xy + face * center)
                b -= sum(e) / 3
            assert all(z == moments[0] for z in moments)


def test_unknown_support():
    # Two unmeasured reservoirs can mimic an affine total first moment at constant total work.
    for v in map(F, DATA["moment_change"]):
        right, left = F(1, 16) - v / 2, F(1, 16) + v / 2
        assert min(right, left) > 0 and right + left == F(1, 8)
        assert v + right - left == 0
