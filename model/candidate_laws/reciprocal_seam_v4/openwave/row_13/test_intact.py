"""Check the path obstruction, sharp colour comparison and calibrated filter."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from . import intact as m
from ..row_14.test_fragment_shape import certify

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    m.check_replay(m.read(), SAVED)


def test_rounded_means_only():
    other = deepcopy(SAVED)
    banks = other["series"]["20"]["banks"]
    banks["quiet_compact"][10] += 1
    m.check_replay(other, SAVED)
    banks["quiet_compact"][10] += 1
    with pytest.raises(ValueError, match="quiet_compact"):
        m.check_replay(other, SAVED)
    banks["quiet_compact"][10] -= 2
    banks["fixed"][10] += 1
    with pytest.raises(ValueError, match="fixed"):
        m.check_replay(other, SAVED)


def test_geometry():
    (w, _, _, f), _, _ = m.e.m.sector(12)
    q = np.asarray(m.e.m.Q)[w]
    floor = (w[:, 5:7] == 1).all(1) & (f[:, 5] == 0) & ((f**2).sum(1) == 12)
    assert floor.sum() == 24
    charge_rows = {tuple(row) for row in q[floor]}
    assert charge_rows == {
        (0, 0, *a, *b, 0, 0)
        for a, b in product([(1, -3, 1, 1), (1, 1, -3, 1)], repeat=2)
    }
    # Independently search backwards for any vacancy between two potential
    # fragments. Ignore terminal colour, flux and all amplitude constraints.
    reachable = [{tuple(i in (0, 11) for i in range(12))}]
    for k in range(20):
        paths = reachable[-1].copy()
        for i in SAVED["layers"][k % 4]:
            paths |= {p[:i] + p[i : i + 2][::-1] + p[i + 2 :] for p in paths}
        reachable.append(paths)
    for t in (12, 16, 20):
        paths = {tuple(row == 0) for row in w[floor]}
        for k in range(t, 0, -1):
            for pattern in paths & reachable[k]:
                a, b = np.flatnonzero(pattern)
                if t == 12:
                    assert not (4 <= a <= 6 or 5 <= b <= 7)
                if t <= 16:
                    assert not (4 <= a and b <= 7)
                assert not (4 <= a <= 6 and b == a + 1)
            for i in SAVED["layers"][(k - 1) % 4]:
                paths |= {p[:i] + p[i : i + 2][::-1] + p[i + 2 :] for p in paths}
        assert tuple(i in (0, 11) for i in range(12)) in paths


def test_colour_rows():
    words, b = m.colour.products()
    repeated = [i for i, w in enumerate(words) if w[::2] == w[1::2]]
    assert len(repeated) == 6
    np.testing.assert_array_equal(b[repeated], np.tile(b[repeated[0]], (6, 1)))
    v = b @ b[repeated[0]]
    assert v @ v == 288 and (v[repeated] ** 2).sum() == 96
    # Symmetric in all three pairs. The first and last signs are both
    # opposite to the two determinants and their middle exchange.
    for i in (0, 2, 4):
        np.testing.assert_array_equal(v[m.colour.action(words, i, i + 1)], v)
    t = m.signal()
    moves, d = m.e.projection()
    assert abs(t @ d) < 1e-14 and abs(t @ moves[2] @ d) < 1e-14
    p = np.eye(5)
    for k in (0, 2, 4):
        p = p @ ((np.eye(5) + moves[k]) / 2)
    np.testing.assert_allclose(p, np.outer(t, t), atol=2e-14, rtol=0)


def test_rates():
    for key, row in SAVED["series"].items():
        t = int(key)
        bank = row["banks"]
        if t in (12, 16, 20):
            certify(bank["floor"], {12: 100_000, 16: 550_000, 20: 570_000}[t])
        if 48 <= t <= 72:
            certify(bank["survival"], 829_000_000_000)
            certify(bank["quiet_compact"], 137_000_000_000)
            certify([-x for x in bank["fixed"]], 6_900_000, sp.eye(6)[:, :3])
            certify(bank["fixed"], 10_000_000, sp.eye(6)[:, 3:])
        if t == 76:
            assert row["bounds"]["score_P"][0] < 0


def test_null_filter():
    for key, row in SAVED["series"].items():
        if int(key) < 48:
            continue
        v = m.e.decode(row["banks"]["multiple"])
        z = (
            np.block([[v.real, -v.imag], [v.imag, v.real]])
            .astype(np.int64)
            .astype(object)
        )
        a = z.T @ z
        # Uniform margin 10^-8 in the Gram matrix beyond the target action.
        r = (
            a
            - np.diag(([10**16] * 6 + [0] * 6) * 2)
            - 10**14 * np.eye(24, dtype=object)
        )
        # Fraction-free elimination on real and imaginary parts.
        prior = 1
        while len(r):
            pivot = r[0, 0]
            assert pivot > 0
            left = pivot * r[1:, 1:] - r[1:, :1] * r[:1, 1:]
            assert not (left % prior).any()
            r = left // prior
            prior = pivot
        u = v / 1e11
        assert np.linalg.norm(u) < 0.02
        decoder = 0.001 * np.linalg.pinv(u)[:6]
        assert np.linalg.norm(decoder, 2) < 1
        np.testing.assert_allclose(
            decoder @ u, 0.001 * np.eye(6, 12), rtol=0, atol=2e-16
        )
