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


def test_complete_resonance_list():
    from sympy import Rational as Q, prod, simplify, sqrt, symbols

    t = symbols("t")
    adj = Matrix.zeros(12)
    for i, j in g.CELL_SEAMS:
        adj[i, j] = adj[j, i] = 1
    spectrum = (5, sqrt(5), -1, -sqrt(5))
    assert adj.charpoly(t).as_expr().expand() == (
        (t-5)*(t+1)**5*(t**2-5)**3).expand()
    denominator = (t-5)*(t+1)*(t**2-5)
    column = ((adj-t*eye(12)).inv()*denominator).applyfunc(simplify)
    weights = ((1-1/sqrt(5))/8, Q(3, 8), (1+1/sqrt(5))/8)
    for mouths in ((0, 2, 8), (3, 1, 10)):
        a, b, c = mouths
        assert column[b, a] == column[c, a] == -2*t
        assert column[a, a].subs(t, 0)/denominator.subs(t, 0) == -Q(2, 5)
        for eigen, expected in zip(spectrum[1:], weights, strict=True):
            p = prod(((adj-r*eye(12))/(eigen-r) for r in spectrum if r != eigen),
                     start=eye(12)).applyfunc(simplify)
            mouth = p[[a, b, c], [a, b, c]]
            assert simplify(1/mouth.inv()[0, 0]-expected) == 0
    levels = [Q(1, 2)*(5-x) for x in spectrum[1:]]
    for left in (Q(1), Q(1, 2)):
        for price in (-Q(1, 4), Q(1, 4)):
            settings = [simplify((left*u-price)/v) for u in levels for v in levels]
            assert all(x > 0 for x in settings)
            assert all(simplify(x-y) != 0 for x, y in g.combinations(settings, 2))
            assert [x for x in settings if x.is_rational] == [left-price/3]


def test_free_field_and_both_chamber_outcomes():
    q = g.field_test()
    assert .98319 < q["visibility"][0] < q["visibility"][1] < .98838
    assert .00218 < q["minimum_bridge_odd"][0] < q["minimum_bridge_odd"][1] < .00316
    for gate in g.GATES:
        h, _, _, _ = g.apparatus(gate, 0, 12, 11)
        w = g.compact_word(gate)
        a = np.r_[w[:12], np.zeros(12)]/np.sqrt(24)
        b = np.r_[np.zeros(12), w[12:]]/np.sqrt(24)
        swaps = g.exchange_route(gate)
        eye = np.eye(24)
        s = eye.copy()
        for x, y in swaps:
            assert h[x, y] < 0
            s[[x, y]] = s[[y, x]]
        np.testing.assert_array_equal(s@s, eye)
        np.testing.assert_array_equal(s@a, b)
        # Reconstruct the physical flux during every transport, on all inputs.
        for start in range(24):
            at, flux = start, 3*int(start >= 12)
            for x, y in swaps:
                if x < 12 <= y:
                    flux = g.route.swap_term(5 if at == x else 4, 5 if at == y else 4, flux).flux
                at = y if at == x else x if at == y else at
                assert flux == 3*int(at >= 12)
            assert s[at, start] == 1
        # The correction is a local exchange exposure on H with no face step.
        flip = eye.astype(complex)
        local = np.eye(12)
        cell = sum(np.outer(local[u]-local[v], local[u]-local[v]) for u, v in g.CELL_SEAMS)
        flip[12:, 12:] = g.expm(-1j*np.pi*cell/6)
        np.testing.assert_allclose(flip@b, -b, atol=1e-14)
        # Arbitrary reference, including orthogonal field marks and a common phase.
        for overlap in (0., .985, 1j, -.4j):
            entangled = np.outer(a, [1., 0.])+np.outer(b, [overlap, np.sqrt(1-abs(overlap)**2)])
            plus = (eye+s)@entangled/(2*np.sqrt(2))
            minus = (eye-s)@entangled/(2*np.sqrt(2))
            restored = plus@plus.conj().T + flip@minus@minus.conj().T@flip.conj().T
            np.testing.assert_allclose(restored, np.outer(a+b, a+b)/2, atol=1e-14)
            assert abs(np.linalg.norm(minus)**2-(1-overlap.real)/2) < 1e-14


def test_unread_charge_and_dephased_control():
    data = g.unread_birth()
    for gate in g.GATES:
        key, a, h, i, j = gate
        x = g.compact_word(gate)/np.sqrt(48)
        p, q = x[a[i]], x[12+h[j]]
        r = data[key]
        assert r["unread"] < 1e-20 and p == q
        assert abs(r["flipped"]-(p+q)**2/2) < 1e-9
        assert abs(r["marked"]-(p*p+q*q)/2) < 1e-9
        assert 0 < r["after_one_min"][0] < r["after_one_min"][1] < p*p
        np.testing.assert_allclose(np.add(r["after_one_min"], r["after_one_max"][::-1]),
                                   3/8, rtol=0, atol=1e-14)
    assert data[79044831427069]["after_one_min"][1] < data[g.route.LEAD]["after_one_min"][0]


def test_missing_flags_and_wrong_source():
    with pytest.raises(ValueError):
        g.decode([0]*4, 0, 12, 11)
    with pytest.raises(ValueError):
        g.verify_source(lambda _: b"unknown")
