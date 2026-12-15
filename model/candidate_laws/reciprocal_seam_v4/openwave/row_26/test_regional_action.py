"""Regional action calibration, witness ranks, spectral brackets and controls."""

from itertools import product
import json

from flint import arb, ctx
import numpy as np
import sympy as sp

from . import regional_action as c
from .test_guide_support import phases


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def matrix(a):
    # All chosen real coordinates for these dyadic products have ≤12 fractional bits.
    s = 4096 * np.asarray(a)
    assert np.array_equal(s, s.round())
    return sp.Matrix(s.astype(int)) / 4096


def ranks(p):
    flat = np.concatenate([a.reshape(7, -1) for a in p], axis=1)
    return matrix(np.vstack([c.data(c.basis())[0], flat.real.T, flat.imag.T])).rank()


def test_static_and_positive_nulls():
    m = c.basis()
    z = (c.WITNESSES @ m.reshape(7, -1)).reshape(3, 7, 7)
    assert np.array_equal(z, z.conj().transpose(0, 2, 1))
    assert np.array_equal(z @ c.g.a.F, c.g.a.F @ z)
    assert np.all(np.trace(z, axis1=1, axis2=2) == 0)
    d = np.array([[1, -1, 0], [0, 1, -1]])
    diff = []
    for t in range(5, 9):
        a = c.block(m, t)
        assert ranks([a]) == 6
        assert not np.any(c.block(z[int(t in (6, 7))], t))
        assert not np.any(d @ c.block(z[2], t) @ d.T)
        diff.append(d @ a @ d.T)
        assert np.array_equal(a[:, 0, 0], a[:, 2, 2])
        assert np.array_equal(
            np.diagonal(a, axis1=1, axis2=2),
            np.diagonal(c.block(m, 5), axis1=1, axis2=2),
        )
    assert ranks(diff) == 6
    assert matrix(c.data(m)).det() == sp.Rational(1, 4096)
    # P W squares to F. On steady inputs the paired cut is a reflection.
    p = np.eye(7)[[6, 3, 2, 1, 5, 4, 0]]
    w = np.eye(7)
    for ij in ("CD", "BF", "AB"):
        i, j = map(c.g.ALL.index, ij)
        s = np.eye(7)
        s[[i, j]] = s[[j, i]]
        w = (np.eye(7) + 1j * s) @ w / (1 + 1j)
    assert np.array_equal(p @ w @ p @ w, c.g.a.F)
    assert np.array_equal(w @ m @ w.conj().T, p @ m @ p.T)


def test_spectral_margins_and_calibration():
    receipt = json.loads(c.OUT.read_text())
    assert receipt == c.receipt()
    with ctx.workprec(160):
        energy, z = phases()
        # Direct eigenvalue of each Hermitian part in the fixed basis.
        columns = [
            [arb(1), *(r for j in (1, 2, 3) for r in ((x**j).real, (x**j).imag))]
            for x in z
        ]
        score = [sum(energy[k] * columns[k][j] for k in range(7)) for j in range(7)]
        inv = matrix(c.data(c.basis())).inv()
        coeff = [
            sum(score[k] * int(inv[k, j].p) / int(inv[k, j].q) for k in range(7))
            for j in range(7)
        ]
        assert sum(abs(x) for x in coeff[1:]) < 32
        # Use the same two single signs from five in both pair decoders.
        products = coeff[3:]
        gains = [
            -coeff[1] - 2 * sum(products) / 3,
            -coeff[2] - 2 * (products[0] + products[2]) / 3,
            *(4 * x / 3 for x in products),
        ]
        assert sum(abs(x) for x in gains) < 32
        for k, s in enumerate(coeff):
            assert abs(s - receipt["energy_reader"][k] / c.SCALE) < 1e-12
        for v, slack in zip(c.WITNESSES, (120, 460, 105), strict=True):
            w = [
                sum(int(a) * r for a, r in zip(v, line, strict=True))
                for line in columns
            ]
            change = sum(a * b for a, b in zip(energy, w, strict=True))
            assert change > arb(slack) * sum(abs(a) for a in w) / 1000
        assert (
            min((-x).exp() / sum((-y).exp() for y in energy) for x in energy)
            > arb(12) / 1000
        )


def test_local_tilt_and_inferred_gibbs_entropy():
    omega, modes, _ = c.g.still_map()
    _, reader = c.decoder()
    close(reader @ c.data(modes), np.eye(7))
    # All eight outcomes of the local product measurement, in the order
    # no mark in the region, then a mark at B,C,D.
    tilt = np.array([[1, np.sqrt(3)], [np.sqrt(3), -1]]) / 2
    signs = np.array(list(product([-1, 1], repeat=3)))
    effects = []
    for label in signs:
        e = np.ones((1, 1))
        for s in label:
            e = np.kron(e, (np.eye(2) + s * tilt) / 2)
        effects.append(e[np.ix_([0, 4, 2, 1], [0, 4, 2, 1])])
    raw = []
    for t in (5, 6):
        r = np.zeros((7, 4, 4), complex)
        r[:, 1:, 1:] = c.block(modes, t)
        r[:, 0, 0] = 1 - r.trace(axis1=1, axis2=2)
        p = np.einsum("mij,sji->ms", r, effects).real
        close(p.sum(axis=1), 1)
        assert p.min() > 0
        n = 0.5 - p @ signs
        if t == 5:
            raw.extend([np.ones(7), n[:, 0], n[:, 1]])
        for j in (1, 2):
            raw.append(
                (4 * p @ (signs[:, 0] * signs[:, j]) - 1 + 2 * n[:, 0] + 2 * n[:, j])
                / 3
            )
    close(raw, c.data(modes))
    p = np.exp(-omega)
    p /= p.sum()
    h = np.einsum("k,kij->ij", c.WITNESSES[0], c.basis())
    ref = np.einsum("k,kij->ij", p, modes)
    assert np.linalg.norm(h) < 10
    assert np.all(
        np.linalg.eigvalsh(ref + np.array([-1, 1])[:, None, None] * h / 1024) > 0
    )
    y = reader @ c.data(h)
    close(-np.log(p) @ y, omega @ y)
    for shift in (-1, 1):
        close(c.block(ref + shift * h / 1024, 5), c.block(ref, 5))
    close(c.data(h)[5:], [-2, -2])


def test_nonsteady_control():
    omega, modes, _ = c.g.still_map()
    eg = np.eye(7)[4] + 1j * np.eye(7)[6]
    arms = np.stack([np.outer(v, v.conj()) / 2 for v in (eg, eg.conj())])
    assert not np.any(c.data(arms)[1:])
    for t in (5, 6):
        assert not np.any(c.block(arms, t))
    actual = np.einsum("k,kij,bji->b", omega, modes, arms).real
    assert abs(actual[0] - actual[1]) > 0.65
