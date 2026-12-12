"""Test six clock proposals on the three-face aperture, with c5 fluctuations.

A normalized contact row picks the same direction in face potential and flux.
A local modular rotation would preserve area, so its one-step symmetric
cross-covariance Y and initial covariance V must satisfy det(Y V⁻¹) = 1.
Shared links see one pure mode. Boundary hands are mixed but fail this test.
"""

from fractions import Fraction as F
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.ringdown import (
    measure as m,
)


def test_six_local_clocks():
    chart = json.loads(m.support.OUT.read_text())["charts"][0]
    links = [(a, b) for a, b, _ in chart["links"]]
    faces = [tuple(face) for face in chart["faces"]]
    rims = [set(m.support.walk(f)) for f in faces]

    def row(a, b):
        return sp.Matrix([int((a, b) in f) - int((b, a) in f) for f in rims])

    M = sp.Matrix.hstack(*(row(a, b) for a, b in links)).T
    L = M.T * M
    assert L == 7 * sp.eye(3) - sp.ones(3)
    projectors = {4: sp.ones(3) / 3, 7: sp.eye(3) - sp.ones(3) / 3}
    h = sp.Rational(1, 3)
    shared = [(664, 688), (664, 667)]
    boundary = [(688, 644), (688, 691), (667, 665), (667, 666)]
    for contact in shared + boundary:
        a, b = (1553752000 + i for i in contact)
        u = row(a, b)
        # Blank-subtracted exp(-i E_ab) kick followed by the actual field step.
        field = ElectricField(links, faces=faces)
        for f, s in zip(faces, u, strict=True):
            field._magnetic[f] = -18 * int(s)
        kicks = []
        for _ in range(3):
            field.step()
            assert field.read(a, b) == -field.read(b, a)
            kicks.append(field.read(a, b))

        # E = M q plus the stationary gradient. Use the canonical pair
        # (u·q, u·Φ)/‖u‖. A static bias cannot change centered covariances.
        V, Y = sp.zeros(2), sp.zeros(2)
        visible = {}
        for lam, projector in projectors.items():
            weight = u.dot(projector * u) / u.dot(u)
            if weight == 0:
                continue
            visible[lam] = weight
            omega = sp.sqrt(lam - (h * lam / 2) ** 2)
            v = sp.Matrix([[1, h * lam / 2], [h * lam / 2, lam]]) / (2 * omega)
            T = sp.Matrix([[1 - h * h * lam, h], [-h * lam, 1]])
            assert T * v * T.T == v and v.det() == sp.Rational(1, 4)
            V += weight * v
            Y += weight * T * v

        area_ratio = sp.radsimp(Y.det() / V.det()).expand()
        if contact in shared:
            assert kicks == [-12, F(-44, 3), F(-160, 27)]
            assert visible == {7: 1}
            assert V.det() == sp.Rational(1, 4) and area_ratio == 1
        else:
            assert kicks == [-6, -8, F(-130, 27)]
            assert m.calibration(kicks) == (F(4, 3), F(-4, 27))
            assert visible == {4: sp.Rational(1, 3), 7: sp.Rational(2, 3)}
            assert (
                V.det()
                == sp.Rational(5, 36) + 85 * sp.sqrt(406) / 14616
                > sp.Rational(1, 4)
            )
            assert area_ratio == (147 - sp.sqrt(406)) / 130 < 1
