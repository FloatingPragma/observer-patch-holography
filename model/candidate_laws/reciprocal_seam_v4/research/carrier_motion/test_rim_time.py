"""Independent word permutations and signed dyadic propagation."""

import json
from itertools import product
from math import log
from pathlib import Path

import numpy as np
import pytest

from . import rim_time as r


def by_permutations():
    w = [s for s in product((0, 1), repeat=6) if sum(s) == 3]
    swaps = [
        [w.index(s[:i] + (s[i + 1], s[i]) + s[i + 2 :]) for s in w] for i in range(5)
    ]
    counts = np.empty((2, 2, 2, 2, 2, 2), dtype=int)
    for x, a, b, z in np.ndindex((2,) * 4):
        u = np.eye(20, dtype=complex)
        for visits, read in [
            ([1, 3], [(2, x)]),
            ([0, 2, 4], [(0, a), (4, b)]),
            ([1, 3], []),
            ([0, 2, 4], []),
            ([1, 3], [(2, z)]),
        ]:
            for i in visits:
                u = (1 - 1j) * u + (1 + 1j) * u[swaps[i]]
            for i, sign in read:
                u = u + (2 * sign - 1) * u[swaps[i]]
        for j, parity in enumerate([-1, 1]):
            # First ten input columns span one representative per complementary pair.
            v = (u + parity * u[:, ::-1])[:, :10]
            for h in (0, 1):
                f = v[10 * h : 10 * h + 10]
                num = int((f.real**2 + f.imag**2).sum()) * r.DEN
                count, rem = divmod(num, 20 * 2**32)
                assert rem == 0
                counts[j, x, a, b, z, h] = count
    return counts


def test_all_branches():
    for t, expected in zip((-1, 1), by_permutations(), strict=True):
        a = r.m.table(t, 0, 0)
        np.testing.assert_array_equal(r.words(a), expected)
        assert r.m.read(a)["ordered_exchange"] == 4.8
        assert r.n.F @ a @ r.n.F.conj().T == pytest.approx(a)
        for e in r.n.basis([0, 1, 4, 5]):
            assert np.trace(e @ (a - r.n.ID)) == 0


def test_early_and_late():
    for t in (-1, 0, 1):
        a = r.m.table(t, 0, 0)
        raw = r.words(a)
        for visit in (3, 4):
            u = (r.n.ID if visit == 3 else r.n.A) @ r.n.B
            p = 0
            for left, right in product(r.signs(0), r.signs(4)):
                k = r.n.P[2] @ u @ left @ right @ r.n.A @ r.n.P[2] @ r.n.B
                p += np.trace(k @ a @ k.conj().T)
            assert p / 20 == 1 / 8
        assert raw[0, :, :, 0, :].sum() * 640 == (71 + 6 * t) * r.DEN
        assert r.register(raw)[:5].sum() * 320 == (199 + 6 * t) * r.DEN


def test_published():
    d = r.report()
    assert json.loads(Path(r.__file__).with_suffix(".json").read_text()) == d
    assert d["minus"]["H_XZ"] > d["blank"]["H_XZ"] > d["plus"]["H_XZ"]
    assert d["minus"]["mean_log_support"] == pytest.approx(0.7 * log(2))
    assert d["plus"]["mean_log_support"] == pytest.approx(log(2))
    assert d["half_jump"] == pytest.approx(0.15 * log(2))
