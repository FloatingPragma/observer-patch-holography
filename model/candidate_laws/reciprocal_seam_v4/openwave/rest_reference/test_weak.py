"""Directed intervals for the nine measurements and independent price controls."""

from itertools import pairwise
import json
from pathlib import Path

from mpmath import iv
import numpy as np
import pytest

from ...runner import check
from . import weak as w

SAVED = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())


def test_replay_and_exterior():
    check(w.read(), SAVED)
    for case in SAVED["trials"]:
        for i, fields in enumerate(case["fields"]):
            divergence = np.zeros(80, dtype=int)
            for (a, b), f in zip(pairwise(SAVED["sites"]), fields, strict=True):
                divergence[a] += f
                divergence[b] -= f
            for cycle, f in zip(SAVED["loops"], [1, case["offset"], -1], strict=True):
                for a, b in pairwise(cycle[1:]):
                    divergence[a] += f
                    divergence[b] -= f
            target = np.zeros(80, dtype=int)
            target[SAVED["sites"]] = 1
            target[SAVED["sites"][i]] = -3
            np.testing.assert_array_equal(divergence, target)


def interval_test(case):
    # Directly propagate unnormalised rays through middle and outer visits.
    g = iv.pi / 4
    d = iv.mpf(case["offset"]) / 27
    q = iv.sqrt(g * g + d * d)
    x = iv.cos(q)
    y = 1j * d * iv.sin(q) / q
    z = 1j * g * iv.sin(q) / q
    idle = iv.exp(1j * d)
    other = iv.exp(-1j * d)
    middle = iv.exp(-1j * g)
    rays = [[(i, 1)] for i in [0, 1, 3]]
    rays.extend([[(i, 1), (i + 1, h)] for i in range(3) for h in (1, 1j)])

    def probability(v, r):
        s = sum(v[i] * h.conjugate() for i, h in r)
        return (s.real**2 + s.imag**2) / len(r)

    for i, r in enumerate(rays):
        v = [iv.mpc(0) for _ in range(4)]
        for j, h in r:
            v[j] = iv.mpc(h.real, h.imag)
        a, b, c, e = v
        t = [
            a * idle,
            middle * ((x + y) * b + z * c),
            middle * ((x - y) * c + z * b),
            e * other,
        ]
        f = t.copy()
        for j, phase in [(0, idle), (2, other)]:
            a, b = t[j : j + 2]
            f[j] = phase * ((1 - 1j) * a + (1 + 1j) * b) / 2
            f[j + 1] = phase * ((1 + 1j) * a + (1 - 1j) * b) / 2
        for j, s in enumerate(rays):
            change = (probability(f, s) - probability(v, s)) / len(r)
            assert abs(change * w.SCALE - case["changes_millionths"][i][j]) < 1


def test_outward_rounding():
    old = iv.dps
    try:
        iv.dps = 36
        for case in SAVED["trials"]:
            interval_test(case)
            w.certify(case["changes_millionths"])
    finally:
        iv.dps = old


def test_every_local_coefficient_and_nonlocal_control():
    for case in SAVED["trials"]:
        u, _ = w.sweep(case["offset"])
        d = np.array([u.conj().T @ a @ u - a for a in w.P])
        z = np.einsum("i,ijk->jk", case["weights"], d)
        rho = np.eye(4) / 4 + z / 8
        change = u @ rho @ u.conj().T - rho
        np.testing.assert_allclose(
            change.diagonal(), [-1 / 8, 0, 0, 1 / 8], atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(change.diagonal(1), 0, atol=1e-14, rtol=0)
        # A conserved, nonconstant reading uses longer coherences.
        k = 1j * (u - u.conj().T)
        assert abs(k[0, 2]) > 0.49
        np.testing.assert_allclose(u.conj().T @ k @ u, k, atol=1e-13, rtol=0)
    with pytest.raises(StopIteration):
        w.certify(np.zeros((9, 9), int))
