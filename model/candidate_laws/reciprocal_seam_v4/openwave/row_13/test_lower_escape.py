"""Independent physical costs and symmetry-sector checks of the lag comparison."""

import json

from flint import ctx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import lower_escape as e


def test_all_lags():
    got = e.read()
    expected = json.loads(e.OUT.read_bytes())
    expected["layouts"] = tuple(map(tuple, expected["layouts"]))
    np.testing.assert_allclose(
        got.pop("clock_bounds"), expected.pop("clock_bounds"), rtol=0, atol=2e-6
    )
    assert got == expected


def test_empty_g_and_single_charge_costs():
    _, slots, _ = e.r.fg.launch.work_order.chart()
    assert np.flatnonzero(slots == 6).tolist() == [45]

    def price(sites, order):
        charges = np.zeros(450, int)
        charges[list(sites)] = order
        assert not charges[45:47].any()
        return int(np.sum((-3 + np.cumsum(charges)[4:449]) ** 2))

    ccl = (1, 1, -3)
    clc = (1, -3, 1)
    assert [price(x, ccl) for x in e.ENDS] == [5608, 5596, 5601]
    assert price((4, 5, 106), ccl) == 5593
    assert price((348, 448, 449), ccl[::-1]) == 6721
    for i, site in enumerate(e.r.SITES):
        assert (
            price(site, clc) == price((28 + i, 141 + i, 142 + i), clc) == 5605 - 7 * i
        )


def test_separated_returns_against_sector():
    # A seven-write return can venture at most three links beyond the
    # initial/final support. Read the exact two panels in native words.
    holders, slots, _ = e.r.fg.launch.work_order.chart()

    def panel(lo, hi, labels, flux):
        path = holders[lo : hi + 1]
        words = dict.fromkeys(path, 0)
        words.update({holders[i]: v for i, v in labels.items()})
        s = Sector(list(zip(path[:-1], path[1:], strict=True)), words, flux)

        def basis(sites, stocks):
            word = dict.fromkeys(path, 0)
            word.update({holders[i]: v for i, v in zip(sites, stocks, strict=True)})
            return s.words.index(tuple(word[i] for i in s.owners))

        u = np.eye(len(s.words))
        for j in range(7):
            h = s._generator(np.flatnonzero(slots[lo:hi] == j))
            u = expm(-1j * (h - s.electric[0] * np.eye(len(h)))) @ u
        return u, basis

    cc, c_index = panel(4, 10, {4: 1, 5: 2}, [-2] + [-1] * 5)
    low, l_index = panel(101, 110, {105: 5}, [-1] * 4 + [-4] * 5)
    li = [l_index([z], [5]) for x, y, z in e.ENDS]
    with ctx.workdps(50):
        observed = e.split(slots, 1)[0][0]
    for j, sign in enumerate((1, -1)):
        v = np.zeros((len(cc), 3))
        for i, (x, y, _) in enumerate(e.ENDS):
            v[c_index([x, y], [1, 2]), i] = 1
            v[c_index([x, y], [2, 1]), i] = sign
        expected = (v.T @ cc @ v / 2) * low[np.ix_(li, li)] * np.exp(-7j * 7 / 108)
        np.testing.assert_allclose(observed[j], expected, rtol=0, atol=3e-14)


def test_certified_upper_on_coherent_orbit():
    rng = np.random.default_rng(17)
    u = np.linalg.qr(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))[0]
    x = np.eye(8)[:, 2]
    for _ in range(10):
        x = u @ x
    steps = [np.linalg.matrix_power(u, k) for k in range(1, 26)]
    a = np.array([np.vdot(x, u @ x) for u in steps])
    y = np.array([u[:2, :2] for u in steps])
    zero = np.zeros(26)
    cap = e.bound(a, y, zero, zero, np.eye(2) / 2)
    assert np.linalg.norm(x[:2]) ** 2 < cap < 1
