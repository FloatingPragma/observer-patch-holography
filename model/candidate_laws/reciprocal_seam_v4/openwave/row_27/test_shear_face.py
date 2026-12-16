"""Independent recurrence with rational coefficients and matched-arm controls."""

from fractions import Fraction as F
import json
from math import sqrt

import pytest

from ...dynamics import Sector

from . import shear_face as s


def propagate(source, target):
    # Unnormalized coordinates. Edges omitted within the two stars cannot
    # enter a walk from source to receiver of length at most three.
    links = [(i, j, row[4 + j]) for i, row in enumerate(s.FACES) for j in (0, 1)]
    q = [F(i == source) for i in range(len(s.FACES))]
    output = []
    prev = [F(0)] * len(q)
    for _ in range(4):
        output.append(q[target])
        lap = [row[3] * k for row, k in zip(s.FACES, q, strict=True)]
        for i, j, n in links + list(s.CROSS):
            lap[i] -= n * q[j]
            lap[j] -= n * q[i]
        prev, q = (
            q,
            [
                2 * k - p - entry / (9 * row[2])
                for k, p, entry, row in zip(q, prev, lap, s.FACES, strict=True)
            ],
        )
    return [s.FACES[target][2] * y for y in output]


def test_reciprocal_transfer():
    first, second = s.paths()
    assert propagate(0, 1) == propagate(1, 0) == [0, 0, first, second]
    assert first == F(1, 81) and second / first == F(253, 54)
    old = json.loads(s.OUT.read_text())
    for k, v in s.report().items():
        if k == "reconstructed":
            for a, b, n in zip(v, old[k], s.READINGS, strict=True):
                assert abs(a - b) < 1e-15
                assert abs(a * s.DEN - n) < 0.5
        elif k == "signed_numerators":
            assert list(v) == old[k]
        else:
            assert old[k] == v
    assert first / sqrt(2) == pytest.approx(0.008729713, abs=5e-10, rel=0)


def test_control():
    assert s.control()["fixed"] == 0
    assert s.control()["late_filter"] == pytest.approx(0.000017459426, abs=1e-16)
    assert s.determinant(s.READINGS, (0, s.READINGS[0])) == s.READINGS[0] ** 2


def test_charge_support():
    # A fork with the same alphabet on every route, including the spare.
    for back, mark, flux in [(0, 4, (0, 0, 0)), (1, 2, (0, 0, 1)), (0, 1, (0, 0, 0))]:
        g = Sector(
            [(1, 0), (1, 2), (1, 3)],
            {0: back, 1: mark, 2: back, 3: back},
            flux,
        )
        assert len(g.words) == 4
        if (back, mark) == (0, 1):
            assert len(set(g.fluxes)) == 4
        else:
            assert set(g.fluxes) == {flux}
