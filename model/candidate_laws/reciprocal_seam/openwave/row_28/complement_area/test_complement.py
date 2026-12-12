"""Compare independent records, pure conditional reductions and curvature signs."""

import json
import numpy as np
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_28.complement_area import (
    measure as m,
)


def test_replay():
    assert m.record() == json.loads((m.HERE / "record.json").read_bytes())


def test_unequal_conditional_weights():
    # The two populated words are orthogonal on each of the three groups,
    # independent of their relative phase and of non-uniform posterior odds.
    for p in [0.0, 0.1, 0.5, 1.0]:
        v = np.zeros((2, 2, 2), complex)
        v[0, 1, 0] = np.sqrt(p)
        v[1, 0, 1] = 1j * np.sqrt(1 - p)
        for group in range(3):
            x = np.moveaxis(v, group, 0).reshape(2, -1)
            np.testing.assert_allclose(
                np.linalg.eigvalsh(x @ x.conj().T), sorted([p, 1 - p])
            )
        for branch in [0, 1]:
            out = np.zeros_like(v)
            out[branch] = v[branch]
            assert np.linalg.matrix_rank(out.reshape(2, -1)) <= 1
            assert np.linalg.matrix_rank(np.moveaxis(out, 1, 0).reshape(2, -1)) <= 1


def test_sign_and_threshold():
    h = m.check_general()
    a, b, c = sp.symbols("a b c")
    for x in [0, sp.Rational(1, 4), sp.Rational(1, 3), sp.Rational(1, 2)]:
        sign = h.subs({a: x, b: x, c: 1 - x}).det()
        assert sp.sign(sign) == sp.sign(1 - 3 * x)
    # Exact three-profile embedding of the common-centre Hessian. The first
    # axis is constant, the other two are orthogonal degree-two harmonics.
    v = sp.Matrix([[1, 1, 1], [1, -1, 0], [1, 1, -2]])
    assert v.T * sp.diag(
        -sp.Rational(2, 3), sp.Rational(1, 2), sp.Rational(1, 6)
    ) * v == sp.eye(3) - sp.ones(3)


def test_nesting_and_off_equator_control():
    # At acceptances 1/5, 1/2, 4/5 use one uniform decile per group.
    # Every chain is nested and both side averages are 16/25 of the middle.
    from itertools import product

    for triple in [(0, 0, 1), (1, 1, 1)]:
        scores = m.entropy_table(triple)
        totals = [0, 0, 0]
        for draws in product(range(10), repeat=3):
            masks = [tuple(int(x < k) for x in draws) for k in [2, 5, 8]]
            assert all(a <= b <= c for a, b, c in zip(*masks, strict=True))
            for j, mask in enumerate(masks):
                totals[j] += scores[mask]
        assert 25 * totals[0] == 16 * totals[1] == 25 * totals[2]
    # cos(chi/R) distinguishes radial order on [0,pi]. Both radius-one
    # and radius-two constructions give proper areas 4pi*(16/25,1,16/25).
    for radius, cosines in [
        (1, [3 / 5, 0, -3 / 5]),
        (2, [np.sqrt(0.84), np.sqrt(0.75), np.sqrt(0.84)]),
    ]:
        np.testing.assert_allclose(
            radius**2 * (1 - np.array(cosines) ** 2), [16 / 25, 1, 16 / 25]
        )
        assert bool(np.all(np.diff(cosines) < 0)) == (radius == 1)
