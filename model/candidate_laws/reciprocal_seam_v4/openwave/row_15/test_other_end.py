"""Reflection, compensator placement and schedule on the held nine."""

import numpy as np

from scipy.sparse import csr_matrix, eye, kron

from . import nine_meter as n
from ..row_14 import mobile_charge as m


def reports(companion, left):
    charge = 3 if companion == 5 else 0
    f = -charge if left else 0
    g = n.guide(False, f)
    x, z, prices = n.bank(companion, False, f)
    # The computational last coordinate is a fixed spectator label. On the
    # left experiment its bookkeeping cut is zero, with the real cut added below.
    w = g.data[0]
    use = w[:, 9] == companion
    word = w[use]
    if left:
        word = np.roll(word, 1, axis=1)
    actual = np.cumsum(np.array(n.s.p.e.m.Q)[word], axis=1)
    assert not np.any(actual[:, -1])
    assert np.array_equal(actual[:, int(left) : int(left) + 8], g.data[-1][use, :8])
    assert np.all(actual[:, 0 if left else 8] == (-charge if left else charge))
    assert np.all(g.data[-1][use, 8] == (0 if left else charge))

    def distribution(y):
        p = (abs(y.reshape(-1, 5)) ** 2).sum(1)
        return np.array([p @ (g.data[-1][:, :8] == k) for k in range(-6, 7)])

    def odd(y, k):
        return np.linalg.norm(y - g.gates[k][0] @ y) ** 2 / 4

    initial = np.array([odd(x, i) for i in range(8)])
    hist = distribution(x)
    pre = np.zeros(8)
    start = x
    for layer in n.LAYERS:
        for i in layer:
            pre[i] = odd(x, i)
        x = g.layer(layer) @ x
        np.testing.assert_allclose(distribution(x), hist, atol=2e-10, rtol=0)
    assert np.linalg.norm(x - z * start) < 1e-10
    price = 4 * (((np.arange(-6, 7) ** 2) @ hist).sum() + charge**2) / 108
    price += np.pi / 2 * pre.sum()
    assert abs(price - prices[0] - 4 * f**2 / 108) < 1e-9
    return hist, pre, initial, prices + 4 * f**2 / 108, z * np.exp(-4j * f**2 / 108)


def test_same_held_guide_and_calendars():
    full = n.s.p.e.m.route(11, False)
    assert full["holders"][0] == 1557806145
    assert full["holders"][1:] == n.s.wiring()["holders"]
    assert (
        tuple(tuple(i - 1 for i in layer if 1 <= i <= 8) for layer in full["layers"])
        == n.LAYERS
    )
    for c, expected in [(4, 3.153180), (5, 2.963475)]:
        d, pre, early, prices, z = reports(c, False)
        other, aligned, at_zero, left, r = reports(c, True)
        np.testing.assert_allclose(d, other[::-1, ::-1], atol=1e-9, rtol=0)
        np.testing.assert_allclose(pre, aligned[::-1], atol=1e-9, rtol=0)
        np.testing.assert_allclose(left, prices, atol=1e-9, rtol=0)
        assert abs(z - r) < 1e-9 and abs(left[0] - expected) < 1e-6
        if c == 5:
            assert early[6] - at_zero[1] > 0.1047
            assert abs(pre[6] - 0.28382848) < 1e-8
            assert abs(at_zero[1] - 0.17910509) < 1e-8
            assert abs(np.arange(-6, 7) @ other[:, 0] + 2.09768446) < 1e-8


def measure_vacancy(c):
    q = 3 * (c == 5)
    data = m.mobile.lift()[0] if c == 4 else m.lift(np.zeros((4200, 1)))[0]
    g = m.Positive(data)
    w, stride, _, cuts = data
    before = n.guide(False, -q)
    old = before.data[0][:, 9] == c
    new = w[:, 9] == 0
    assert np.array_equal(before.data[0][old, :9], w[new, :9])
    assert np.array_equal(before.data[-1][old, :9], cuts[new, :9])
    v, _, cost = n.bank(c, False, -q)
    x = np.zeros((len(w), 5), complex)
    x[new] = v.reshape(-1, 5)[old]
    x = x.reshape(-1)
    # Uniform vacancy rank among the zero-charge positions.
    k = 2 if c == 4 else 3
    _, ids, count = np.unique(
        np.where(w == 0, 4, w) @ stride, return_inverse=True, return_counts=True
    )
    assert np.all(count == k)
    j = csr_matrix((np.ones(len(w)), (ids, np.arange(len(w)))))
    projection = kron(j.T @ j, eye(5), format="csr") / k
    for swap, _ in g.gates:
        d = swap @ projection - projection @ swap
        assert np.linalg.norm(d.data) < 1e-12
    assert abs(np.linalg.norm(projection @ x) ** 2 - 1 / k) < 1e-12
    x = np.column_stack((x, np.sqrt(k) * (projection @ x)))
    prices = [g.generator(links) for links in n.s.LAYERS]
    turns = [g.layer(links) for links in n.s.LAYERS]
    initial = (x[:, 0].conj() @ (prices[0] @ x[:, 0])).real
    cut = (q**2) / 108

    def end(x):
        weights = (abs(x[:, 0].reshape(-1, 5)) ** 2).sum(1)
        return np.bincount(w[:, 9], weights=weights, minlength=6)

    d = []
    for sweep in range(100):
        row = 4 * cut
        for i, (u, h) in enumerate(zip(turns, prices, strict=True)):
            row = row + ((h @ x) * x.conj()).sum(0).real
            x = u @ x
            if sweep == 0 and i == 2:
                rates = end(x)
                odd = np.linalg.norm(x[:, 0] - g.gates[8][0] @ x[:, 0]) ** 2 / 4
        d.append(row)
        if sweep == 0:
            work = (x[:, 0].conj() @ (prices[0] @ x[:, 0])).real - initial
            assert abs(work - (rates[1] + 9 * rates[5]) / 108) < 1e-11
            assert abs(work - np.pi / 2 * (0.5 - odd)) < 1e-11
            assert abs(row[0] - (cost[0] + 4 * cut + np.pi / 4 + work)) < 1e-11
    np.testing.assert_allclose(
        x[:, 1], np.sqrt(k) * (projection @ x[:, 0]), atol=1e-12, rtol=0
    )
    return work, np.array(d)


def test_open_only_the_vacancy():
    (wn, a), (wp, b) = [measure_vacancy(c) for c in (4, 5)]
    np.testing.assert_allclose([wn, wp], [0.006512996, 0.008792994], atol=1e-9, rtol=0)
    d = a - b
    np.testing.assert_allclose(
        [d[:i].mean(0) for i in (1, 10, 100)],
        [[0.18742420, 0.11713766], [0.18103760, 0.11979392], [0.16650294, 0.12576183]],
        atol=1e-8,
        rtol=0,
    )
    assert np.all(d.min(0) > [0.07600, 0.01068])
    assert list(d.argmin(0) + 1) == [4, 52]
