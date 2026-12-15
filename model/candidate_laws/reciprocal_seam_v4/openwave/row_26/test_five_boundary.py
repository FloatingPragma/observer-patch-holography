"""Which one-time end reports can distinguish a change of ordered source?"""

from fractions import Fraction as F
from functools import lru_cache
from math import log

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import five_reference as f
from ..row_27 import five_history as history


def columns(stock, centres):
    eye, odd, words = f.ref.signs(stock)
    t = [eye - acb(1, 1) * odd(i, i + 1) for i in range(4)]
    mirror = acb_mat([[int(a == b[::-1]) for a in words] for b in words])
    u = mirror * t[1] * t[3]
    h = (u + f.ref.dag(u)) / 2 - acb(0, 1) * (u - f.ref.dag(u))
    early = odd(0, 4)
    v = t[0] * t[1]
    late = f.ref.dag(v) * early * v
    c = odd(1, 2) + odd(2, 3) + odd(1, 3)
    obs = [eye, odd(1, 2), odd(3, 4), early, late, odd(1, 3), c * (2 * c - 3 * eye) / 9]
    return f.ref.traces(eye, h, obs, centres)


@lru_cache(maxsize=1)
def derivative():
    # Unit slope for Q, vanishing slopes on both walls and both end snapshots.
    with ctx.workprec(384):
        cols = [c for stock, centres in f.MODES for c in columns(stock, centres)]
        cols.append([arb(1)] + [arb(1) / 3] * 5 + [arb(1) / 27])
        m = acb_mat([c[:5] for c in cols]).transpose()
        assert arb(".01058") < abs(m.det()) < arb(".01059")
        v = m.solve(acb_mat([[x] for x in (0, arb(1) / 2, 0, 0, 0)]))
        for i in range(5):
            assert v[i, 0].imag.contains(0)
            assert abs(v[i, 0]) < 1 and v[i, 0].real.rad() < arb("1e-18")
        # Independent change of the alternating rate with Q,p,h fixed.
        basis = acb_mat([c[:3] + c[5:] for c in cols]).transpose()
        assert abs(basis.det()) > 0
        alt = m * basis.solve(acb_mat([[0], [0], [0], [0], [1]]))
        assert alt[3, 0].real > arb("3.84") and alt[4, 0].real > arb("4.07")
        return np.array([float(v[i, 0].real) for i in range(5)])


def pair_sectors():
    # Full 9x9 probability operators, prior to any particular end detector.
    frames = [(np.kron(u, u), w) for u, w in f.e.frames()]
    for pair in ((0, 1), (3, 4), (0, 4)):
        modes = list(f.modes())
        for j, visit in enumerate(f.VISITS):
            marginals = []
            for v in modes:
                x = np.moveaxis(v.reshape((3,) * 5), pair, (0, 1)).reshape(9, 27)
                z = x @ x.conj().T
                marginals.append(sum(w * u @ z @ u.conj().T for u, w in frames))
            yield pair, j, np.array([*marginals, np.eye(9) / 9])
            modes = [f.step(v, visit) for v in modes]


def test_fixed_wall_and_endpoint_marginals():
    dw = derivative()
    np.testing.assert_allclose(
        dw,
        [0.97295706, 0.14965373, -0.47590272, 0.25541148, -0.90211954],
        atol=6e-9,
        rtol=0,
    )
    assert min(f.certificate() - abs(dw) / 20) > 0.016
    w = history.mixtures()
    delta = 64 * (np.array(w["sign_plus"]) - w["sign_minus"])
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    odd = (np.eye(9) - swap) / 2
    for pair, j, sectors in pair_sectors():
        np.testing.assert_allclose(
            np.einsum("i,ijk->jk", dw, sectors), 0, rtol=0, atol=3e-13
        )
        prices = np.einsum("ij,kji->k", odd, sectors).real
        if pair == (0, 4):
            target = 4.07159 if j == 2 else 3.84802
            assert abs(delta @ prices - target) < 1e-5
        else:
            assert abs(delta @ prices) < 1e-12
            assert abs(w["reference"] @ prices - 0.09140126) < 1e-8


def test_active_comparison_and_wall_entropy():
    dw = derivative()
    observed = np.array(
        [
            [np.trace(a @ f.triple(z)).real for z in f.modes()]
            + [np.trace(a).real / 27]
            for a in history.statistics()
        ]
    )
    slope = observed @ dw
    np.testing.assert_allclose(
        slope[[0, 1, 2, 4]], [0, 0.5, 0.5, 1], atol=2e-13, rtol=0
    )
    tag = np.array(history.signal.schedule()[4, 6], float) @ slope
    assert 0.108 < tag < 0.1081
    w = history.mixtures()
    source = 32 * (np.array(w["source_plus"]) - w["source_minus"])
    delta = observed @ source
    np.testing.assert_allclose(delta, [0, 0, 0, 0, 1, 0], rtol=0, atol=2e-13)
    p = observed @ w["reference"]
    wall = p[4] - 2 * p[1]
    r = (3 - wall) / 4
    assert 0.24 < log(r / (1 - r)) / 4 < 0.25


def test_two_first_matches_and_one_wall():
    def first(stop):
        c, left, right, h, q, a = history.signal.schedule()[stop]
        return np.array([c, left + right, h, q, a], dtype=object)

    x, y = first((4, 6)), first((0, 11))
    wall = np.array([0, -2, 0, 1, 0], dtype=object)
    assert list(256 * (5 * x - 6 * y) + 67 * wall) == [F(-236, 3), 0, 0, 5, 0]
    assert x[2] == F(3, 64) and y[2] == F(5, 128)
    assert x[1] * y[2] != y[1] * x[2]
    p = 0.242052563
    point = np.array([1, p, p, 0.575506383, 0.013228074])
    for row in (x, y):
        assert 0.34 < row @ point < 0.36
