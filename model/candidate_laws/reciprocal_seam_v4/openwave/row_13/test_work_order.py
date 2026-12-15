"""Check irregular electric phases, charge sectors and collision support."""

from itertools import permutations
import json
from math import pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import work_order as m, work_cycle


def test_receipt():
    row = m.read()
    assert row == json.loads(m.OUT.read_bytes())
    a, b = row["bounds"]
    assert a["probability_times_10pow12"] < 6 * 10**6
    assert b["probability_times_10pow12"] < 500000


def test_single_gap_and_centroid_control():
    _, times, _ = m.chart()
    assert np.flatnonzero(times == 6).tolist() == [45]
    x = np.array([220, 221, 222])
    price, dipole = [], []
    for shift in ((0, 0, 0), (-2, 1, 1), (-1, -1, 2)):
        places = x + 64 * np.array(shift)
        assert places.sum() == x.sum() and m.START <= min(places) < max(places) <= m.END
        a, b = np.diff(places)
        assert sorted([a, b]) == [1, 1 if not any(shift) else 193]
        for labels, expected in (
            ((1, 2, 5), 2 * a + 6 * b),
            ((1, 5, 2), 2 * a + 2 * b),
            ((5, 1, 2), 6 * a + 2 * b),
        ):
            words = np.zeros(456, int)
            words[places] = labels
            assert tuple(words[45:47]) == (0, 0)  # G sign is even.
            q = np.array(CHARGE_THIRDS)[words]
            cuts = -3 + np.cumsum(q[m.START : m.END + 1])
            assert cuts[-1] == -4
            electric = cuts[:-1] @ cuts[:-1]
            s = (m.END - places) @ q[places]
            assert (cuts[:-1] + 3).sum() == s
            assert electric + 7 * s - 9 * 445 == expected
            assert expected >= 4 + 2 * (max(a, b) - 1)
            if labels[1] == 5:
                price.append(electric)
                dipole.append(s)
    assert price[1] - price[0] == -22 * 64 and price[2] - price[0] == 34 * 64
    assert 17 * price[1] + 11 * price[2] == 28 * price[0]
    assert 17 * dipole[1] + 11 * dipole[2] - 28 * dipole[0] == 4 * 384


def test_native_times_and_interference():
    _, times, _ = m.chart()
    x = 220
    grid = np.arange(len(times) + 1)
    for b in (-3 / 108, 5 / 108, 27 / 108):
        v = np.eye(len(grid), dtype=complex)[:, x : x + 3].copy()
        h = np.diag([0.0, b]) + pi / 4 * np.array([[1, -1], [-1, 1]])
        hop = np.diag([1, np.exp(1j * b)]) @ expm(-1j * h)
        for t in range(70):
            active = np.flatnonzero(times == t % 7)
            for i in active:
                v[i : i + 2] = hop @ v[i : i + 2]
            v *= np.exp(-1j * b * grid[:, None])
            if t in (13, 42, 69):
                alt = np.column_stack(
                    [m.replay(times, j, b, t + 1) for j in range(x, x + 3)]
                )
                np.testing.assert_allclose(alt, v, rtol=0, atol=2e-11)
        if b == -3 / 108:
            assert abs(v[x, 0]) ** 2 > 0.024
            assert abs(m.replay(times, x, b, 70, False)[x]) ** 2 < 0.008


def slopes(order, field):
    values = []
    for q in order:
        values.append(field**2 - (field + q) ** 2)
        field += q
    return tuple(values)


def test_order_and_contact_discrepancies():
    assert {abs(q) for p in permutations((1, 1, -3)) for q in slopes(p, -3)} == set(
        m.RATES
    )
    for p in permutations((1, -3)):
        assert slopes(p, 1) == (-3, 3)
    path, ref = work_cycle.sector(5)
    labels = dict.fromkeys(path, 0)
    labels[path[1]], labels[path[2]], labels[path[3]] = 1, 2, 5
    flux = [-3, -2, -1, -4, -4]
    tr = Sector(ref.edges, labels, [flux[path.index(a)] for a, _ in ref.edges])
    words = np.array([[w[tr.owners.index(i)] for i in path] for w in tr.words])
    positions = np.nonzero(words)[1].reshape(len(words), 3)
    charge = {1: 1, 2: 1, 5: -3}
    letters = np.take_along_axis(words, positions, axis=1)
    for active in tr.layers:
        actual = expm(-1j * tr._generator(active))
        shared = np.zeros(len(words), bool)
        exchange = np.zeros((6, 6))
        for k in active:
            j = path.index(ref.edges[k][0])
            shared |= (words[:, j] != 0) & (words[:, j + 1] != 0)
            exchange[j : j + 2, j : j + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
        free = {
            b: expm(-1j * (exchange + np.diag(np.arange(6) * b / 108)))
            for q in m.RATES
            for b in (-q, q)
        }
        for col, w in enumerate(letters):
            coeff = slopes([charge[i] for i in w], -3)
            candidate = np.all(letters == w, axis=1).astype(complex) * np.exp(
                -1j * 5 * 16 / 108
            )
            for j, b in enumerate(coeff):
                candidate *= free[b][positions[:, j], positions[col, j]]
            np.testing.assert_allclose(
                candidate[~shared], actual[~shared, col], rtol=0, atol=2e-13
            )


def test_uniform_upper_does_not_change_charge_propagation():
    path, pair = work_cycle.sector(5)
    triple = Sector(
        pair.edges,
        {
            i: (4 if i == path[0] else v)
            for i, v in zip(pair.owners, pair.initial, strict=True)
        },
        pair.fluxes[0],
    )
    spread = np.zeros((len(triple.words), len(pair.words)))
    sharp = np.zeros_like(spread)
    for j, w in enumerate(triple.words):
        col = pair.words.index(tuple(0 if v == 4 else v for v in w))
        spread[j, col] = 0.5
        sharp[j, col] = float(
            w.index(4) == min(i for i, v in enumerate(w) if v in (0, 4))
        )
    np.testing.assert_array_equal(spread.T @ spread, np.eye(len(pair.words)))
    errs = []
    for layer in pair.layers:
        a = triple._generator(layer)
        b = pair._generator(layer)
        np.testing.assert_allclose(a @ spread, spread @ b, atol=1e-14, rtol=0)
        errs.append(np.linalg.norm(a @ sharp - sharp @ b))
    assert min(errs) > 1
