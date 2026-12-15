"""Check calibration from distinct readouts, including the obstruction at size four."""

from itertools import combinations
import json
from math import log

import numpy as np
import sympy as sp

from . import joint_regions as r, six_radii as six


def close(x, y, tol=3e-14):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def components(n):
    ident = np.eye(3**n)
    sites = np.arange(3**n).reshape((3,) * n)
    a = [
        (ident - ident[sites.swapaxes(i, j).ravel()]) / 2
        for i, j in combinations(range(n), 2)
    ]
    return a


def test_overlapping_registers_and_clock():
    assert r.report() == json.loads(r.OUT.read_bytes())
    blank = r.prepare(6)
    assert np.trace(blank) > 1 - 2e-14
    for perm in six.SWAP:
        close(blank[perm, :][:, perm], blank)
    for n in (2, 3):
        c = sum(components(n))
        sigma = r.prepare(n)
        p, vec = np.linalg.eigh(sigma)
        gap = log(28 / 17) if n == 2 else 2 * log(2) / 3
        # This is the full modular operator, not only the three sector totals.
        close((vec * (-np.log(p / p[-1]))) @ vec.T, gap * c)
        if n == 2:
            close(
                (vec * np.exp(1j * np.log(p / p[-1]) * np.pi / (2 * gap))) @ vec.T,
                np.eye(9) - (1 + 1j) * c,
            )
        for ids in combinations(range(6), n):
            close(r.marginal(blank, ids), sigma)


def test_no_third_colour_exception():
    a, c, b = components(3)
    eye = np.eye(27)

    def score(left, m):
        turn = eye - (1 + 1j) * left
        return left + 2 * turn.conj().T @ m @ turn

    avg = (score(a, b) + score(b, a)) / 2
    change = np.zeros_like(eye)
    change[5, 5], change[0, 0] = 1, -1
    close(avg, a + b + c)
    sigma = r.prepare(3)
    close(r.derivative(sigma, change, 3), log(2))
    # Entropy of the actual full joint list at nearby nonzero admixtures.
    v = np.linalg.eigh(avg)[1]

    def entropy(x):
        p = np.diag(v.conj().T @ (sigma + x * change) @ v).real
        assert min(p) > 0
        return -p @ np.log(p)

    step = 2**-18
    close((entropy(step) - entropy(-step)) / (2 * step), log(2), 1e-8)
    old = np.eye(27) * (51 / 73) / 27 + (22 / 73) * r.sector(3)[0][1] / 10
    # a=22/73 gives p=17/73 and identical *complete* pair lists.
    close(np.trace(old.reshape(9, 3, 9, 3), axis1=1, axis2=3), r.prepare(2))
    assert abs(r.derivative(old, change, 3) - log(2)) > 0.02


def test_saturation_and_controls():
    for target in (0.01, 0.20800081649487137, 17 / 73, 0.31):
        q, s, beta = r.read_scale(target)
        assert 0 < beta < s
        close(np.trace(r.prepare(2, q) @ components(2)[0]), target)
        sigma = r.prepare(3, q)
        p, v = np.linalg.eigh(sigma)
        assert p.min() > 0
        c = sum(components(3))
        close(np.trace(c @ sigma), 3 * target)
        close((v * (-np.log(p / p[-1]))) @ v.T, beta * c, 2e-11)
        # Keeping p fixed and moving +1,-2,+1 across sectors loses entropy.
        f = np.array([10, 16 * q, q * q]) / (10 + 16 * q + q * q)
        g = f + 0.25 * f[-1] * np.array([1, -2, 1])
        close((g - f) @ np.array([0, 1.5, 3]), 0)
        dims = np.array([10, 16, 1])
        loss = g @ np.log(g / dims) - f @ np.log(f / dims)
        assert loss > 1e-10
        close(loss, g @ np.log(g / f))


def test_four_to_three():
    lower = r.sector(3)
    table = []
    for _, proj in r.sector(4):
        x = np.trace(proj.reshape(27, 3, 27, 3), axis1=1, axis2=3)
        row = [round(np.trace(x @ p)) for _, p in lower]
        table.append(row)
        close(
            x,
            sum(
                mult * p / np.trace(p) for mult, (_, p) in zip(row, lower, strict=True)
            ),
        )
    assert table == [[15, 0, 0], [15, 30, 0], [0, 12, 0], [0, 6, 3]]
    for k, (_, proj) in enumerate(lower):
        lifted = np.kron(proj, np.eye(3))
        idx = np.arange(81).reshape((3,) * 4)
        offsets = [idx.swapaxes(j, 3).ravel() for j in range(4)]
        average = sum(lifted[np.ix_(perm, perm)] for perm in offsets) / 4
        close(
            average,
            sum(
                row[k] * h / np.trace(h)
                for row, (_, h) in zip(table, r.sector(4), strict=True)
            ),
        )
    u = sp.Symbol("u")
    w = (
        sp.Matrix([[1, u**2, u**3, u**4]])
        * sp.Matrix(table)
        * sp.diag(sp.Rational(1, 10), sp.Rational(1, 16), 1)
    )
    assert (
        sp.expand(
            w[1] ** 2 - w[0] * w[2] - sp.Rational(9, 64) * u**4 * (u - 1) ** 3 * (u + 7)
        )
        == 0
    )
    close(r.frequencies(r.prepare(4), 4) * 73, [29, 33, 8, 3], 1e-12)


def test_physical_marker_perturbations():
    # All six calibrated readings by the independent isolated-turn analyser.
    data = json.loads(r.OUT.read_bytes())
    for label, input_data in six.launches():
        if label == "dephased":
            continue
        change = input_data - np.eye(6) / 6
        assert np.linalg.norm(change, 2) / 512 < 27 / 73 / 729
        measured = data["converted_changes"][label]
        for layer in (1, 0):
            close(np.array(measured) / r.UNIT, six.scores(change, layer)[0])
