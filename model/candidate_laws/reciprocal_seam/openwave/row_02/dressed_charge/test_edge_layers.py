"""Audit matching periods with explicit bond exponentials and a tilted pulse control."""

from fractions import Fraction as F
from math import gcd

import numpy as np
from scipy.linalg import expm, schur

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    charged_edge as edge, edge_clock as clock, edge_layers as layers, frame_reference,
)


def test_any_full_swap_schedule_up_to_two_billion_comparisons():
    def atan(x, terms):
        return sum(F((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(terms))

    lo = 16*atan(5, 20)-4*atan(239, 21)
    hi = 16*atan(5, 21)-4*atan(239, 20)
    a, b = 574608215261, 2540326050
    orbit, eps, error = 65*2_000_000_000, F(42, 10**24), F(2, 10**10)
    assert gcd(a, b) == 1 and orbit < 56*b
    assert F(3141, 1000) < lo < hi < F(3142, 1000)
    assert a-error < 72*b*lo < 72*b*hi < a+error
    assert 56*(4+36*eps) < 72*lo
    assert orbit*(b*36*eps+error/56) < 1


def test_full_booked_swaps():
    for m in range(1, 17):
        u = layers.period(m)
        n = len(u)
        assert n <= 65 and max(map(abs, edge.costs(m))) <= 4
        path = list(range(0, n, 2))+list(range(n-2, 0, -2))
        assert np.argmax(abs(u), axis=0)[path].tolist() == path[1:]+[0]
        turn = F(8*m-2, 36)
        np.testing.assert_allclose(np.linalg.matrix_power(u, n),
                                   np.exp(-2j*float(turn))*np.eye(n), atol=1e-14)
        assert min(turn, max(F(3141, 1000)-turn, turn-F(3142, 1000))) > n*F(14, 10000)


def test_all_lengths_and_counter():
    assert (23/64)**8 < (73/clock.WIDTH)**2
    for gain in (1, 2):
        for m in range(1, 17):
            lo, hi = layers.certificate(m, gain)
            u = layers.period(m, gain)
            angles = np.sort(-np.angle(np.linalg.eigvals(u))/2)
            assert lo < angles[0] < hi and angles[1] > .044
        v = np.diag(np.exp(-1j*np.array(edge.costs(11))/36))
        d = np.diff(np.eye(len(v)), axis=0)
        a, b = [v@expm(-1j*gain*(r.T@r)/6) for r in (d[::2], d[1::2])]
        np.testing.assert_allclose(b@a, layers.period(11, gain), atol=1e-14)
        t, z = schur(b@a, output="complex")
        w = t.diagonal()
        waits = (1-w**64)/(64*(1-w))
        delays = np.r_[0, 1 << np.arange(11)]
        expected = (w**delays[:, None])@(abs(z[0])**2*waits**8)
        np.testing.assert_allclose(list(layers.scores(gain)), expected, rtol=0, atol=1e-11)
        data = layers.run(gain)
        left, right = data["per_comparison"]
        lo, hi = layers.certificate(11, gain)
        assert left < lo < hi < right and left*right > 0
        assert data["period_counts"]["delay"] == (64 if gain == 1 else 1024)


def test_tilted_control_and_sharp_cut():
    target = frame_reference.ELECTRON/frame_reference.PLANCK
    for m in range(1, 17):
        lo, hi = edge.certificate(m)
        assert 5*lo/6 > target if m <= 10 else F(133, 125)*hi < target
    a, b = np.zeros((2, 45, 45), dtype=int)
    a[-1, -1] = 1
    for i, t in enumerate((6, 3, 4, 4)+(3, 3, 4, 4)*10):
        (a, b)[i % 2][i:i+2, i:i+2] += [[t, -6], [-6, 36//t]]
    np.testing.assert_array_equal(a+b, edge.jacobi(11))
    tilted = expm(-1j*b/18)@expm(-1j*a/18)
    actual = layers.period(11, 2)
    for i, trace in ((2, 13), (4, 15)):
        p = sum(abs(actual[i+1:, i])**2)
        q = sum(abs(tilted[i+1:, i])**2)
        assert abs(p-np.sin(1/3)**2) < 1e-14
        assert abs(q-(12*np.sin(trace/36)/trace)**2) < 1e-14
        assert p-q > .0006
