"""Check the charged reduction, aperture and endpoint price arithmetic."""

import json
from itertools import permutations

from flint import acb, arb, ctx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import fragment_flight as m


def test_sector_signs_on_all_columns():
    # Compare the reduction with distinct labels 1,2,5 at every position.
    # The smaller panel retains original visit numbers, including waits.
    holders, times, _ = m.work_order.chart()
    left, right = 219, 225
    path = holders[left : right + 1]
    labels = dict.fromkeys(path, 0)
    labels.update(zip(path[1:4], [1, 5, 2], strict=True))
    edges = list(zip(path[:-1], path[1:], strict=True))
    tr = Sector(edges, labels, [-3, -2, -5, -4, -4, -4])
    pos, rungs, phase, layers = m.prepare(left, right, times)
    price0 = 16 * (right - left) - 7 * (221 - left)
    lift = np.zeros((len(tr.words), len(pos), 2))
    for k, w in enumerate(tr.words):
        x = [i for i in range(left, right + 1) if w[tr.owners.index(holders[i])]]
        stocks = [w[tr.owners.index(holders[i])] for i in x]
        col = np.flatnonzero((pos == x).all(axis=1))[stocks.index(5)]
        assert abs(108 * tr.electric[k] - price0 - rungs[col]) < 1e-12
        lift[k, col] = [1, 1 if stocks.index(1) < stocks.index(2) else -1]
    lift /= np.sqrt(2)
    eye = np.eye(len(pos), dtype=complex)
    for j, layer in enumerate(layers):
        h = tr._generator(np.flatnonzero(times[left:right] == j))
        native = expm(-1j * (h - np.eye(len(h)) * price0 / 108))
        for k in range(0, len(pos), 3):
            v = np.tile(eye[:, k : k + 3], 2)
            m.visit(v, phase, layer)
            for sign in range(2):
                u = lift[:, :, sign]
                np.testing.assert_allclose(
                    native @ u[:, k : k + 3],
                    u @ v[:, 3 * sign : 3 * sign + 3],
                    rtol=0,
                    atol=2e-13,
                )


def test_phase_errors():
    with ctx.workdps(50):
        g = arb.pi() / 4
        for k in range(-40, 41):
            d = arb(k) / 216
            h = (d * d + g * g).sqrt()
            t = acb(0, g * h.sin() / h)
            a, b = acb(0, -g - d).exp(), acb(0, -g + d).exp()
            u = acb(h.cos(), d * h.sin() / h)
            for exact, observed in zip(
                [a * u, a * t, b * t, b * u.conjugate()], m.rotations(k), strict=True
            ):
                assert abs(exact - acb(complex(observed))) < arb(1) / 10**13
        for k in range(-1800, 1801):
            z = acb(0, -arb(k) / 108).exp()
            assert abs(z - acb(complex(np.exp(-1j * k / 108)))) < arb(1) / 10**13


def test_g_price_and_reach():
    _, times, _ = m.work_order.chart()
    assert np.flatnonzero(times == 6).tolist() == [45]
    lo, hi = m.START[0], m.START[-1]
    for k in range(420):
        lo -= int(times[lo - 1] == k % 7)
        hi += int(times[hi] == k % 7)
        if k == 97:
            assert (lo, hi) == (196, 244)
    assert (lo, hi) == (105, 335)
    assert m.LEFT < 196 and m.RIGHT > 244

    def observe(sites):
        q = np.zeros(456, int)
        q[list(sites)] = [1, -3, 1]
        prefix = np.cumsum(q[4:449])
        return np.array([sum((prefix - 3) ** 2), sum(prefix)])

    for sites, change in zip(m.SHIFTS, ([3, 1], [-4, 2]), strict=True):
        assert np.array_equal(observe(sites) - observe(m.START), change)
        assert np.array_equal(np.diff(sites), [6, 1])


def test_full_panel_and_displaced_order():
    _, times, _ = m.work_order.chart()
    pos, rungs, _, layers = m.prepare(m.LEFT, m.RIGHT, times)
    assert len(pos) == 202575 and max(abs(rungs)) <= 1800
    assert np.all(np.diff(pos, axis=1) > 0)
    for _, ops, _ in layers:
        for u, v, *_ in ops:
            assert np.unique(np.r_[u, v]).size == len(u) * 2
            assert max(abs(rungs[u] - rungs[v]), default=0) <= 40
    for order in set(permutations([1, 1, -3])):
        entering = -3
        slope = []
        for q in order:
            slope.append(entering**2 - (entering + q) ** 2)
            entering += q
        assert entering == -4 and sum(slope) == -7


def test_replay():
    old = json.loads(m.OUT.read_bytes())
    read = m.read()
    assert old["manifest"] == read["manifest"]
    for key in ("holders", "translated_holders", "scale"):
        assert old[key] == read[key]
    for sign in ("even", "odd"):
        for arm in ("native", "no_electric"):
            x, y = old[arm][sign], read[arm][sign]
            assert x["peak_write"] == y["peak_write"]
            assert abs(x["peak_upper"] - y["peak_upper"]) <= 1
            for name, r in y["stops"].items():
                for key, val in r.items():
                    before = x["stops"][name][key]
                    if key == "CLC_means":
                        for lab, a in val.items():
                            assert abs(a - before[lab]) < 1e-7
                    elif key == "translated_CLC":
                        for s, t in zip(val, before, strict=True):
                            assert s["delta_rungs"] == t["delta_rungs"]
                            np.testing.assert_allclose(
                                s["probability"], t["probability"], rtol=0, atol=1
                            )
                    else:
                        np.testing.assert_allclose(before, val, rtol=0, atol=1)
        y = read["native"][sign]
        assert y["peak_upper"] < 6_600_000
        assert y["stops"]["350"]["also_close"][0] > 170_000
        assert read["no_electric"][sign]["stops"]["98"]["gap"][0] > 380_000_000
        row = y["stops"]["98"]
        assert min(row["lower"][0], row["higher"][0]) > 3000
        assert min(v["probability"][0] for v in row["translated_CLC"]) > 120_000
        mean = row["CLC_means"]
        assert (mean["delta_rungs"] < 0) == (sign == "even")
        assert mean["delta_rungs"] + 7 * mean["delta_S"] > 18
