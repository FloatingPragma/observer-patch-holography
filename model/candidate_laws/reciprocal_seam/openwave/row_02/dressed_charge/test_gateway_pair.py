"""Audit confinement without using the clock filter's tolerance or the fitting code."""
from fractions import Fraction
from math import factorial

import numpy as np
import pytest
from sympy import Matrix, eye

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import gateway_pair as g


def certified_remainder(h, exits, dimension):
    """Fixed-point enclosure of the squared Frobenius norm after 2^17 guards."""
    scale = 2**96
    # Degree 48 Taylor at -i h/144 by Horner, rounding each real component down.
    # Operator error per rounding is <= sqrt(2)*24/scale. The sum through
    # Horner is < e^3 times this. Bound the exact series tail separately.
    assert max(abs(h).sum(axis=1)) <= 3*144
    assert 21*3**49*scale < factorial(49)
    real = scale*np.eye(24, dtype=object)
    imag = real*0
    unit = real
    for j in range(48, 0, -1):
        real, imag = unit+(h@imag)//(144*j), (-h@real)//(144*j)
    real[exits] = 0
    imag[exits] = 0
    error = 21*34+1
    for _ in range(17):
        real, imag = (real@real-imag@imag)//scale, (real@imag+imag@real)//scale
        # The exact step is contractive. Squaring amplifies operator error
        # by at most 2+error/scale, followed by one entrywise rounding.
        error = 2*error+(error*error+scale-1)//scale+34
    assert error < scale
    # Difference of squared Frobenius norms <= 24*(2 + error/scale)*error/scale.
    upper = (real*real+imag*imag).sum()+72*error*scale
    assert (upper-dimension*scale**2)*10**6 < 169*scale**2


def invisible(h, exits):
    # A finite intersection stabilizes precisely when it is invariant under h.
    probes = eye(24)[list(exits), :]
    rows = probes
    for _ in range(24):
        probes = probes*h
        old = rows
        rows = rows.col_join(probes)
        if rows.rank() == old.rank():
            return Matrix.hstack(*rows.nullspace())
    raise ArithmeticError("observability did not stabilize")


@pytest.mark.parametrize("opening", [0, -3])
def test_exact_visible_projection(opening):
    gate = g.GATES[2]
    sign = 1 if opening == 0 else -1
    for left in (12, 6):
        for right in (left, left-sign, left+sign):
            h, exits, start, peer = g.apparatus(gate, opening, left, right)
            t = invisible(Matrix(h), exits)
            certified_remainder(h, exits, t.cols)
            p = t*(t.T*t).inv()*t.T
            if right == left-sign:
                assert t.cols == 5 and p[start, start]*16 == 3
                assert p[:, start]*16 == Matrix(g.compact_word(gate).tolist())
                assert Matrix(h)*t == 12*left*t
            else:
                assert t.cols == 4 and p[start, start] == p[peer, peer] == 0


def test_same_two_cell_question_on_all_five_apertures():
    edges = {frozenset(e) for e in g.CELL_SEAMS}
    for rotation, ports in [([2, 11, 8, 1, 9, 4, 7, 10, 0, 5, 6, 3], (0, 2, 8)),
                            ([2, 10, 9, 1, 5, 11, 8, 6, 7, 0, 3, 4], (3, 1, 10))]:
        assert {frozenset((rotation[a], rotation[b])) for a, b in g.CELL_SEAMS} == edges
        assert tuple(rotation[i] for i in ports) == ports[1:]+ports[:1]
    for _, a, h, _, _ in g.GATES:
        assert set(a) == {0, 2, 8} and set(h) == {3, 1, 10}


def test_five_fresh_captures_after_the_last_guard():
    rows = g.leads()
    for gate in g.GATES:
        opening = rows[gate[0]]["birthThirds"]
        w = g.compact_word(gate)
        assert w@w == 48
        for left in (6, 12):
            right = left-(1 if opening == 0 else -1)
            h, exits, start, peer = g.apparatus(gate, opening, left, right)
            np.testing.assert_array_equal(w[exits], 0)
            np.testing.assert_array_equal(h@w, 12*left*w)
            assert w[start] == w[peer] == 3
            # Reconstruct the surviving word by diagonalizing the step and
            # using a different initial test on the input side of the dwell.
            e, u = np.linalg.eigh(h)
            unitary = (u*np.exp(-1j*e/144))@u.T
            follow = unitary.copy()
            follow[:, exits] = 0
            # Five exact invariant directions. Check contraction on the entire
            # complement after just one eighth of the accepted comparisons.
            block = np.linalg.matrix_power(follow, g.STEPS//8)
            assert np.linalg.svd(block, compute_uv=False)[5] < .013
            v = np.linalg.matrix_power(block, 8)[:, start]
            # Diagonalization can mix degenerate vectors at O(steps * eps).
            np.testing.assert_allclose(v/v[start], w/3, atol=1e-8, rtol=0)
            assert abs(np.linalg.norm(v)**2-3/16) < 1e-8
            assert np.linalg.norm(h@v-12*left*v) < 1e-10


def test_independent_energy_and_phase_counters():
    for left, bank in g.run().items():
        target = left/4
        for key, row in bank["banks"].items():
            assert row["energy"][0] < target < row["energy"][1]
            assert row["hand"]["energy"][0] < target < row["hand"]["energy"][1]
            assert abs(row["pass_rate"]-3/16) < 1e-9
            assert max(row["other_pass"]) < 1e-12
            assert row["rejected"] > 0
            np.testing.assert_allclose(np.array(row["flags"])/g.N, [.05, .05, .5, 0, .375],
                                       atol=g.RADIUS, rtol=0)
            # Pair norm 984. For each chamber, 5616 squared directed
            # differences over unordered pairs with exactly one end in the bond.
            close = bank["close"][key]
            field = 12528 if row["opening"] == 0 else -5184
            expected = (Fraction(5616*(left+row["right"]), 24*984)
                        + Fraction(field, 36*984))
            assert close["energy"][0] < expected < close["energy"][1] < 2*target
        assert len(bank["joint"]) == 10
        for joint in bank["joint"]:
            assert joint["energy"][0] < 2*target < joint["energy"][1]
            assert joint["rejected"] > 0


def test_missing_flags_and_wrong_source():
    with pytest.raises(ValueError):
        g.decode([0]*4, 0, 12, 11)
    with pytest.raises(ValueError):
        g.verify_source(lambda _: b"unknown")
