"""Exact observability, a finite silence bound and the transfer minor at B."""

from fractions import Fraction
from math import factorial

import numpy as np
from sympy import GF, Matrix
from sympy.polys.matrices import DomainMatrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_survival as s


def test_native_columns_and_signed_field():
    incoming, outgoing, strict, issued = s.apparatus()
    assert len(s.DL) == 156 and len(s.ULL) == 858 and strict.sum() == 22
    assert s.EDGES == tuple(s.w.ob.marker.frame_turns.CELL_SEAMS)+((1, 12),)
    for words in (s.DL, s.ULL):
        h = s.twice(words)
        assert not (h != h.T).nnz
        for i, word in enumerate(words):
            a, b, e = s.contact(word)
            assert e == s.BASE+3*(12 in (word if words is s.DL else word[1:]))
            assert h.getrow(i).sum() == -(e != s.BASE)
            terms = s.repair_terms(a, b, e)
            if words is s.DL and strict[i]:
                assert (a, b) in ((0, 6), (6, 0))
                assert len(terms) == 4 and len({t.collar for t in terms}) == 2
                for t in terms:
                    assert t.collar[1] == (2 if a else -2)
                    assert {t.left, t.right} == {4, 5}
                    assert t.flux == s.BASE+3*(t.right == 5)
                    assert 2*t.amplitude == (1 if t.left == 4 else -1)
                    if a:
                        u, l = (1, 12) if t.left == 4 else (12, 1)
                        row = s.ULL.index((u, *sorted((l, word[1]))))
                        np.testing.assert_array_equal(issued[row], int(2*t.amplitude)*incoming[i])
            else:
                t, = terms
                assert (t.left, t.right, t.flux, t.amplitude, t.collar) == (a, b, e, 1, None)
    x, y = incoming@s.pair()/np.sqrt(2), outgoing@s.pair()/np.sqrt(66)
    for z in (x, y):
        np.testing.assert_allclose(z.T@z, np.eye(4), atol=1e-14)
    np.testing.assert_array_equal(issued.T@issued, 2*incoming[strict].T@incoming[strict])


def scaled_pair():
    h, c, _ = s.w.chamber()
    return 10*c, 10*c-h@c


def product(x, y):
    a, b = x
    c, d = y
    return a@c+10*b@d, a@d+b@c


def test_first_service_exact():
    a, b = scaled_pair()
    assert a.trace() == 2400 and b.trace() == 0
    np.testing.assert_array_equal(product((a, b), (a, b)), (600*a, 600*b))
    on = [1 in pair for pair in s.w.PAIRS]
    x, y = product((a[:, on], b[:, on]), (a[on], b[on]))
    delta = (x-100*a, y-100*b)
    assert all(t.trace() == 0 for t in delta)
    np.testing.assert_array_equal(product(delta, delta), (4320000*a, 4320000*b))


def test_all_persistent_directions_miss_the_input():
    incoming, _, strict, _ = s.apparatus()
    h = s.twice(s.DL).toarray()
    assert abs(h).sum(axis=1).max() == 22
    eye = np.eye(len(h), dtype=np.int64)
    shifted = h-10*eye
    assert abs(shifted).sum(axis=1).max() == 12
    columns = [eye[:, strict]]
    for _ in range(11):
        columns.append(shifted@columns[-1])
    stack = np.column_stack(columns)
    mat = DomainMatrix.from_list_sympy(*stack.T.shape, stack.T.tolist())
    assert mat.convert_to(GF(1009)).rank() == 125
    dark = np.array(mat.nullspace().to_list(), dtype=object)
    assert dark.shape == (31, 156)
    assert not (dark@stack).any() and not (dark@h@stack).any()
    assert not (dark@incoming@s.w.chamber()[1]).any()


def test_finite_oscillation_bound():
    # Fixed-point Horner evaluation and squaring. Error derivation in WEAK_SURVIVAL.
    incoming, _, strict, _ = s.apparatus()
    eye = np.eye(len(s.DL), dtype=np.int64)
    h = s.twice(s.DL).toarray()-10*eye
    high, scale = 2**43, 2**29

    def nearest(x, d):
        return (x+d//2)//d

    a, b = high*eye, np.zeros_like(eye)
    for j in range(24, 0, -1):
        a, b = high*eye+nearest(h@b, 4*j), nearest(-h@a, 4*j)
    a, b = nearest(a, high//scale), nearest(b, high//scale)
    a[:, strict] = b[:, strict] = 0
    for _ in range(15):
        a, b = nearest(a@a-b@b, scale), nearest(a@b+b@a, scale)
    gram = np.zeros((66, 66), dtype=object)
    for m in (a, b):
        x = (m@incoming).astype(object)
        gram += x.T@x
    r, t = (int((gram*f).sum()) for f in scaled_pair())
    assert t > 0 and 3163**2 > 10*1000**2
    assert (1000*r+3163*t)*10**8 < 1000*1200*scale**2*19**2
    eps = Fraction(3**25, factorial(25))+21*Fraction(111, high)+2*Fraction(111, scale)
    assert s.ATTEMPTS == 2**15
    x = s.ATTEMPTS*eps
    assert 0 < x < 1 and x/(1-x) < Fraction(138, 10000)
    assert Fraction(138+19, 10000)**2 < Fraction(1, 4000)


def test_other_inventory_directions_can_remain_quiet():
    # A skew pair in the two-dimensional slow subspace vanishing at the mouth.
    adjacency = np.zeros((12, 12))
    for i, j in s.EDGES[:-1]:
        adjacency[i, j] = adjacency[j, i] = 1
    odd = np.eye(12)-np.eye(12)[s.w.ob.chamber()[2]]
    p = (np.eye(12)+adjacency/np.sqrt(5))@odd/4
    p -= np.outer(p[:, 1], p[1])/p[1, 1]
    u, v = np.linalg.eigh(p)[1][:, -2:].T
    skew = np.pad((np.outer(u, v)-np.outer(v, u))/np.sqrt(2), (0, 1))
    state = np.array([skew[d, l] for d, l in s.DL])
    assert abs(np.linalg.norm(state)-1) < 1e-14
    assert np.linalg.norm(state[s.apparatus()[2]]) < 1e-14
    assert np.linalg.norm(s.twice(s.DL)@state-2*(5-np.sqrt(5))*state) < 1e-14


def test_exact_transfer_and_aperture_controls():
    _, outgoing, _, issued = s.apparatus()
    a, b = scaled_pair()
    h = s.twice(s.ULL)
    for _ in range(2):
        k = outgoing.T@issued
        assert not any(t.any() for t in product((a@k, b@k), (a, b)))
        issued = h@issued
    p = a+162*b
    assert (162**2-10) % 1009 == 0
    part = p[:, [0, 1, 3, 4]]
    assert Matrix(part.T@(outgoing.T@issued)@part).det() % 1009 == 565
    parked = s.quiet(edges=(s.BRIDGE,))
    np.testing.assert_allclose(parked[1], parked[s.ATTEMPTS], atol=1e-10)
    assert not s.transfer(edges=(s.BRIDGE,)).any()


def test_fresh_comparison_banks():
    data = s.run()
    b = data["receiver"]
    assert b["missed"]+b["quiet"] == 2**60 and b["strict"] == 0
    assert 1e-8 < b["first_upper"] < 1.1e-8 and 0 < b["repeated_upper"] < 1.38e-10
    unit, half = data["controls"].values()
    q = unit["quiet"]
    for row in (unit, half):
        for result in (*row["quiet"].values(), row["return_to_line"]):
            assert sum(result["counts"]) == s.SHOTS
            assert 0 <= result["range"][0] <= result["range"][1] <= 1
    assert q[s.ATTEMPTS]["range"][1] < 1.2e-6
    assert q[256]["range"][1] < .08 < half["quiet"][256]["range"][0]
    assert 3.2e-5 < unit["return_to_line"]["range"][0] < 3.3e-5
    assert half["return_to_line"]["counts"][1] < 900000
    assert 1800000 < unit["return_to_line"]["counts"][1] < 2100000
    assert data["copied_field"]["counts"][1] > 2100000
