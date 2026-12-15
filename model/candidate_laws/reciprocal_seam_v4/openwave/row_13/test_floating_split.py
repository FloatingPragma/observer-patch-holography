"""Direct small-path returns, exact full-path bounds and independent price controls."""

from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from . import floating_split as f


def test_all_ages():
    receipt = json.loads(f.OUT.read_text())
    assert receipt == json.loads(json.dumps(f.report()))
    lo, hi = f.RATE
    # Local transfer on a screened flank: both cut squares in [0,9].
    z = hi**2 + Q(9, 216) ** 2
    assert z < 1
    assert (lo * (1 - z / 6 + z**2 / 120 - z**3 / 5040)) ** 2 > 1 - Q(".708") ** 2
    assert Q(".354") ** 2 > Q(1, 8)
    fringe = json.loads(f.OUT.with_name("free_return.json").read_text())
    eps = Q(".0001")
    for side, r, c, cap, mean, repeat in [
        ("N", 4, ".65", ".9945", ".765", ".279"),
        ("P", 3, ".63", ".9999", ".803", ".367"),
    ]:
        b = f.CAP[r] * f.CAP[4]
        assert (1 + b) / 2 + eps < Q(mean) and b * b + eps < Q(repeat)
        a, d, u, v = [2 * Q(x, fringe["unit"]) - 1 for x in fringe["hits"][side]]
        t = Q(c) + 8 * eps
        m = (a + d) / 2
        assert min(a, d) > t and (a - t) * (d - t) > (u - m) ** 2 + (v - m) ** 2
        x = 2 * (Q(cap) - eps) - 1 - b * Q(c)
        assert Q(c) > b and x > 0 and x * x > (1 - b * b) * (1 - Q(c) ** 2)


def test_actual_charge_turns():
    # Neutral slots in uniform upper/vacancy order. All positives
    # here have the same colour. The occupancy test needs no sign premise.
    _, visits = f.n.chart()
    for r, guard in [(3, 1), (4, 1), (4, 0)]:
        size = r + 6 + 2 * guard
        slots = visits[45 - guard : 45 - guard + size - 1]
        words = []
        for empty in combinations(range(size), 2 + 2 * guard):
            filled = sorted(set(range(size)) - set(empty))
            for lower in combinations(filled, r - 2):
                words.append(
                    tuple(-3 if j in lower else int(j in filled) for j in range(size))
                )
        index = {w: i for i, w in enumerate(words)}
        w = np.array(words)
        cuts = w.cumsum(axis=1) - 3 * (r == 3)
        assert not cuts[:, -1].any()
        electric = diags((cuts**2).sum(axis=1) / 108, format="csr")
        layers = [electric.copy() for _ in range(7)]
        for j, t in enumerate(slots):
            u = w.copy()
            u[:, [j, j + 1]] = w[:, [j + 1, j]]
            swap = csr_matrix(
                (np.ones(len(w)), (np.arange(len(w)), [index[tuple(a)] for a in u])),
                shape=electric.shape,
            )
            layers[t - 1] += np.pi / 4 * (diags(np.ones(len(w))) - swap)
        charged = np.where(w != 0)[1].reshape(len(w), r + 4)
        keep = (
            (charged[:, r - 1] - charged[:, 0] == r - 1)
            & (charged[:, -1] - charged[:, r] == 3)
            & (charged[:, r] - charged[:, r - 1] > 1)
            & (charged[:, 0] >= guard)
            & (charged[:, -1] < size - guard)
            & (cuts[np.arange(len(w)), charged[:, r - 1]] == 0)
        )
        live = np.zeros((len(w), keep.sum()))
        live[keep] = np.eye(keep.sum())
        for h in layers:
            live = expm_multiply(-1j * h, live)
        ret = live[keep]
        if guard:
            assert np.linalg.norm(ret, 2) < float(f.CAP[r] * f.CAP[4])
        else:
            # Cutting the two surrounding links changes the wall
            # amplitudes and invalidates the full-path norm bound.
            assert np.linalg.norm(ret, 2) > 0.55
        start = charged[keep, 0]
        assert np.max(abs(ret[start[:, None] != start])) > 0.01
        # Holding all exchanges and retaining electric waits gives certain return.
        parked = np.diag(np.exp(-7j * electric.diagonal()[keep]))
        np.testing.assert_allclose(
            parked.conj().T @ parked, np.eye(len(ret)), atol=1e-13, rtol=0
        )


def test_suppliers():
    # Same incoming A reading as the earlier 457-holder experiment.
    data = json.loads(f.n.OUT.read_text())
    row = data["N"]["free"][0]
    a, d, u, v = [
        Q(x, data["unit"])
        + Q(sum(z[j] for z in row["odd"].values()), data["unit"]) * 2 * f.RATE[0]
        for j, x in enumerate(row["electric"])
    ]
    m = (a + d) / 2
    for bound in [Q(".873"), Q(".928")]:
        # Four probes. Include the g enclosure, switches and rounding.
        assert abs(m - bound) > Q(".0005")
        assert (abs(m - bound) - Q(".0005")) ** 2 > (m - u) ** 2 + (m - v) ** 2 + (
            m - a
        ) ** 2
    assert Q(".873") < m < Q(".928")
    receipt = json.loads(f.OUT.read_text())
    for p, floor, w, excess in zip(
        [Q(".97"), Q(".9999")],
        receipt["tight_floor"],
        [Q(".21"), Q(1, 7)],
        [Q(".026"), Q(".0008")],
        strict=True,
    ):
        slack = p * Q(floor) - Q(".928") - excess - Q(".00012")
        assert slack > 0 and slack**2 > (4 * f.RATE[1] * w) ** 2 * p * (1 - p)
    # A is part of the launch. Compact P, or wide N, at a single
    # terminal choice. Same .000035 pulse guard and switch allowance.
    cost = Q(".00012") + 167 * (Q(".000035") + Q(1, 10**9))
    assert 446 * Q(9, 108) - Q(11, 108) - 18 * f.RATE[1] - cost > 22
    assert max(map(Q, receipt["wide_upper"])) + cost + Q(".03") < Q(".873")


def test_wide_quartet():
    # Check the first moments by summing over placements of three
    # positives and one lower. The extra upper has zero field.
    rows = []
    for places in combinations(range(10), 4):
        for j in places:
            rows.append([-3 if i == j else int(i in places) for i in range(10)])
    w = np.asarray(rows)
    n = len(w)
    assert (w.cumsum(axis=1) ** 2).sum() == 22 * n
    assert np.all(((w[:, :-1] == 1) & (w[:, 1:] == 1)).sum(axis=0) * 90 == 6 * n)
    assert np.all((w != 0).sum(axis=0) * 10 == 4 * n)
