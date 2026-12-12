"""An integer check of the spectral and directional predictions."""

import json
from math import sqrt

import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_turns as frame
from model.candidate_laws.reciprocal_seam.openwave.premises.spin_and_exchange import lifts


def test_product_table_against_exact_registered_words():
    turns = lifts.exact_vertex_turns(*frame.identity.oriented_cell_frames())
    entries = json.loads(lifts.CERT.read_bytes())["port_maps_and_native_word_witnesses"]
    values = []
    for entry in entries:
        u = sp.eye(2)
        for port in min(entry["vertex_generator_words"], key=lambda a: (len(a), a)):
            u = (turns[port][1]*u).applyfunc(sp.expand)
        values.extend((u, -u))
    assert len({tuple(u) for u in values}) == 120
    assert values[112] == sp.diag(sp.I, -sp.I)
    # Store 4 times each realified matrix as a + sqrt(5) b, a and b integral.
    coefficients = []
    for u in values:
        r, s = u.applyfunc(sp.re), u.applyfunc(sp.im)
        real = 4*r.row_join(-s).col_join(s.row_join(r))
        a = real.subs(sp.sqrt(5), 0)
        b = (real-a).applyfunc(lambda q: sp.expand(q*sp.sqrt(5)/5))
        assert all(t.is_Integer for t in (*a, *b))
        coefficients.append((a.tolist(), b.tolist()))
    a, b = np.array(coefficients, dtype=np.int64).transpose(1, 0, 2, 3)
    prod = frame.group().prod
    np.testing.assert_array_equal(a[:, None]@a+5*b[:, None]@b, 4*a[prod])
    np.testing.assert_array_equal(a[:, None]@b+b[:, None]@a, 4*b[prod])


def test_registration_and_all_frame_products():
    g = frame.group()
    entries = json.loads((frame.identity.COUPLED/"gauge/atomic-rechart.json").read_bytes())
    maps = tuple(row["map"] for row in entries["port_maps_and_native_word_witnesses"])
    edges = sorted(frame.CELL_SEAMS)
    for k, perm in enumerate(maps):
        np.testing.assert_array_equal(g.dest[2*k], [
            edges.index(tuple(sorted((perm[i], perm[j])))) for i, j in edges])
    assert len(set(map(tuple, g.dest))) == 60
    assert np.array_equal(g.prod[1], np.arange(120)^1)
    np.testing.assert_array_equal(g.dest[g.prod], g.dest[:, g.dest])
    np.testing.assert_array_equal(g.power[g.prod], (g.power[:, g.dest]+g.power[None, :, :]) % 4)
    for t in g.turns:
        powers = [0]
        for _ in range(5):
            powers.append(g.prod[t, powers[-1]])
        assert powers[-1] == 0
        assert np.trace(g.bearings.T @ g.bearings[g.dest[t]]/10) == pytest.approx((1+sqrt(5))/2)


def test_gaussian_integer_spectrum_and_all_bearing_overlaps():
    g = frame.group()
    # X is the sum, without the 1/12. Work in pairs of integer arrays.
    re = np.zeros((30, 30), dtype=np.int64)
    im = np.zeros_like(re)
    for j in g.turns:
        for i, end in enumerate(g.dest[j]):
            power = g.power[j, i]
            (im if power % 2 else re)[end, i] += (1, -1, -1, 1)[power]
    assert np.array_equal(re.T, re) and np.array_equal(im.T, -im)
    x = np.block([[re, -im], [im, re]])
    unit = np.eye(60, dtype=np.int64)
    x2, x3 = x@x, x@x@x
    assert not np.any((x2+6*x-36*unit)@(x+3*unit)@(x-2*unit))
    # 1800 P = A + sqrt(5) B for the eigenvalue -3(1+sqrt(5)).
    a = 5*x3+65*x2+30*x-360*unit
    b = -3*x3-27*x2-6*x+144*unit
    assert a.trace() == 7200 and b.trace() == 0
    np.testing.assert_array_equal(a@a+5*b@b, 1800*a)
    np.testing.assert_array_equal(a@b+b@a, 1800*b)
    np.testing.assert_array_equal(x@a, -3*a-15*b)
    np.testing.assert_array_equal(x@b, -3*a-3*b)
    full = (a+sqrt(5)*b)/1800
    np.testing.assert_allclose(frame.projector(), full[:30, :30]+1j*full[30:, :30], atol=1e-14)
    # 4 times each unit seam midpoint in the slow frame is integral in Z[sqrt(5)].
    v = frame.identity.oriented_cell_frames()[0]
    vec = []
    for i, j in sorted(frame.CELL_SEAMS):
        vec.append([sp.expand((sp.sqrt(5)-1)*t) for t in v[:, i]+v[:, j]])
    slow = sp.Matrix(vec)
    u = slow.subs(sp.sqrt(5), 0)
    w = (slow-u).applyfunc(lambda q: sp.expand(q*sp.sqrt(5)/5))
    assert all(t.is_Integer for t in (*u, *w))
    u, w = np.array(u, dtype=np.int64), np.array(w, dtype=np.int64)
    assert np.all(np.diag(u@u.T+5*w@w.T) == 16)

    def combine(t):
        return t[:30, :30]+t[30:, :30]
    # Compare both coefficients of 450 |P_ij|² = 1 + x_i dot x_j.
    np.testing.assert_array_equal(combine(a*a+5*b*b), 450*(16+u@u.T+5*w@w.T))
    np.testing.assert_array_equal(combine(2*a*b), 450*(u@w.T+w@u.T))


def test_changed_local_frames_and_stock_controls():
    g = frame.group()
    rephase = np.array([0, 112, 1, 113])[np.arange(30) % 4]
    section = g.prod[g.section, rephase]
    unit = np.diag((-1j)**(np.arange(30) % 4))
    changed = frame.matrices(section=section)
    np.testing.assert_array_equal(changed, unit.conj().T @ frame.matrices() @ unit)
    with pytest.raises(ValueError):
        frame.matrices(section=np.roll(g.section, 1))
    # Upper over vacancy, determinant over vacancy, lower over an upper.
    for char, minus in ((1j, True), (1, False), (-1, False)):
        ops = frame.matrices(char)
        x, y = ops[32], ops[86]
        np.testing.assert_array_equal(x@y, (-1 if minus else 1)*(y@x))
        if minus:
            np.testing.assert_allclose(frame.selector(ops), frame.selector(frame.matrices()).conj())
        else:
            assert np.linalg.norm(frame.selector(ops)[:, 4]) > .01
            np.testing.assert_array_equal(ops[1], np.eye(30))


def test_held_charge_and_count_bounds():
    row = frame.readout()
    assert row["herald"] == pytest.approx(1/147)
    assert row["order_minus"] == pytest.approx(1.)
    lo, hi = row["counts"]["ratio"]
    assert (3-sqrt(5))/2 < lo < row["ratio"] < hi
    assert row["ratio"] == pytest.approx((3+sqrt(5))/2)
