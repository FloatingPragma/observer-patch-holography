"""Independent sign means and exact certificates for all nine causal cuts."""

import json
from itertools import product

import numpy as np
import sympy as sp
from flint import ctx

from . import rim_sampling as a
from .test_guide_support import phases


def exact(m):
    return sp.Matrix(m).applyfunc(lambda x: sp.Rational(float(x)))


def test_single_cut_inverse():
    saved = a.receipt()
    assert saved == json.loads(a.OUT.read_text())
    assert saved["cuts"]["10"]["BCD"] == [10, 9, 6]
    for i, j in product(range(3), repeat=2):
        matrix = exact(a.readings(a.m.basis(), i, j))
        assert matrix.rank() == saved["cuts"][str(i) + str(j)]["rank"]
        assert matrix.rank() == 6 + int((i, j) in [(1, 0), (1, 1), (2, 0), (2, 1)])
    sub = exact(a.readings(a.m.basis(), 1, 0)[list(a.SAMPLE)])
    assert sub.det() == -sp.Rational(5, 16384)
    gain = np.array(saved["phase_decoder"]) / a.SCALE
    assert sum(abs(gain[1:])) < 14.14
    # Product measurements on the three local letters. All other outcomes
    # are retained. Sum first over signs not needed for a given product.
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([0, 1])
    eye = np.eye(2)
    ops = [
        (eye, eye, eye),
        (eye, z, eye),
        (x, x, eye),
        (-x, y, eye),
        (x, eye, x),
        (eye, x, x),
        (eye, y, x),
    ]
    local = np.stack([np.kron(b, np.kron(c, d)) for b, c, d in ops])
    embed = np.eye(8)[:, [0, 4, 2, 1, 0, 0, 0]]
    # Outside labels stay distinguishable. Remove spurious outside coherences.
    op = embed.T @ local @ embed
    for i in [0, 4, 5, 6]:
        for j in range(7):
            if i != j:
                op[:, i, j] = op[:, j, i] = 0
    u = a.r.cut(9, 1, 0)
    omega, v, _ = a.r.g.a.modes()
    observed = np.einsum("xi,axz,zi->ai", (u @ v).conj(), op, u @ v).real
    np.testing.assert_allclose(gain @ observed, omega, atol=3e-10)
    w = np.array(saved["weight_decoder"]) / a.SCALE
    np.testing.assert_allclose(w @ observed, np.eye(7), atol=3e-10)


def test_quiet_zero_cut_scores():
    with ctx.workprec(140):
        o, _ = phases()
        w = [
            a.H[0]
            + sum(
                a.H[2 * k - 1] * (k * q).cos() - a.H[2 * k] * (k * q).sin()
                for k in (1, 2, 3)
            )
            for q in o
        ]
        price = sum(q * u for q, u in zip(o, w, strict=True))
        assert -0.283 < price and price < -0.282
    for t, i, j in product([9, 10], range(3), range(3)):
        d = 64 * a.local_block(t, i, j)
        np.testing.assert_array_equal(d, d.conj().T)
        np.testing.assert_array_equal(d, d.round())
        assert (
            d[0, 0].real >= 104
            and d[0, 0].real * d[1, 1].real - (d[0, 1].real ** 2 + d[0, 1].imag ** 2)
            >= 9720
        )
