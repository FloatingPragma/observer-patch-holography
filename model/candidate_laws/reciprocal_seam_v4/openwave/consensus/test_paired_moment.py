"""Replay the two filters with independent full generators on short paths."""

import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import paired_moment as p


def native(h, program, erase=False):
    size, tap = p.s.field.geometry(h)
    base = tap - 2
    labels = dict.fromkeys(range(size), 0)
    labels[base + 1] = 4
    s = Sector([(j, j + 1) for j in range(size - 1)], labels, [0] * (size - 1))
    pos = np.array([word.index(4) for word in s.words])

    def step(start):
        return expm(-1j * s._generator(range(start, size - 1, 2)))

    sweep = step(1) @ step(0)
    path = np.eye(size, dtype=complex)
    for count, group in program:
        loc = [base + j for j in group]
        if count:
            path = expm(-1j * count * s._generator(loc)) @ path
        else:
            path[np.isin(pos, loc)] = 0
    # A shutter at the launch cut resolves every site and forgets the answer.
    y = path @ s.launch()
    v = np.diag(y) if erase else y[:, None]
    out = []
    for _ in range(h + 1):
        out.append(np.linalg.norm(y.conj() @ v) ** 2)
        v = sweep @ v
    return np.array(out)


def test_sharp_launch_and_filter():
    starts, rates = p.experiment(4)
    target = p.s.field.PILOTS * np.array([1 / np.sqrt(2), -0.5j])
    np.testing.assert_allclose(starts[2:6], target, atol=1e-14, rtol=0)
    for k, program in enumerate((p.E, p.D)):
        np.testing.assert_allclose(native(4, program), rates[:, k], atol=2e-14, rtol=0)
    assert abs(native(1, p.E, True)[0] * native(1, p.D, True)[0] - 1 / 512) < 1e-14


def test_ordered_alternative():
    # Full reachable space with a parked reference, in the one-mark representation.
    size, tap = p.s.field.geometry(3)
    pair = np.array([[p.s.A, p.s.B], [p.s.B, p.s.A]])
    sweep = np.kron(np.eye(size // 2), pair)
    sweep[1:-1] = np.kron(np.eye(size // 2 - 1), pair) @ sweep[1:-1]
    lagged = []
    for profile in p.s.field.PILOTS.T:
        f = np.zeros(size)
        f[tap : tap + 4] = profile
        lagged.append([np.linalg.matrix_power(sweep.conj().T, t) @ f for t in range(4)])
    vectors = np.array([np.kron(a, b) for a, b in zip(*lagged, strict=True)])
    cov = vectors.conj() @ vectors.T
    assert abs(cov[1, 0] + 0.25 + 0.5j) < 1e-13
    # J_t(s,u) = (<v_t,u>, s v_t) on the cyclic pair space.
    scalar, sites = 1, np.zeros(size * size)
    for t in (0, 1, 1, 0):
        scalar, sites = np.vdot(vectors[t], sites), scalar * vectors[t]
    assert abs(scalar - 5 / 16) < 1e-13
    assert abs(1 + 2 * abs(cov[1, 0]) ** 2 - 13 / 8) < 1e-13


def test_long_receipt():
    old = json.loads(p.OUT.read_bytes())
    result = p.report()
    for d in (old, result):
        assert d["launch"] == [0.5, 0.25] and d["scrambled_zero"] == 1 / 512
        assert d["horizon"] == 770 and d["max_error"] < 1e-12
        assert abs(d["samples"][1]["joint"] - 5 / 1024) < 1e-14
    for x, y in zip(old["samples"], result["samples"], strict=True):
        for k in x:
            np.testing.assert_allclose(x[k], y[k], rtol=1e-8, atol=1e-22)
