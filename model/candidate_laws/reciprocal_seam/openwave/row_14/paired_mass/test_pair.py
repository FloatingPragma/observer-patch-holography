"""Independent real-space flux replay and transport bounds from the archive."""

from itertools import product
from fractions import Fraction as F
import json

import networkx as nx
import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.sparse import kron, eye, vstack

from model.candidate_laws.reciprocal_seam.openwave.row_14.paired_mass import pair
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire

REC = json.loads((pair.HERE / "result.json").read_bytes())


def test_certificates():
    assert pair.run() == REC


def test_minimum():
    assert next(
        (k, i, j, h)
        for k in range(1, 8)
        for i, j, h in product(range(1, 8), repeat=3)
        if i == 3 * j and i + j + h == k
    ) == (5, 3, 1, 1)


def check(a, band):
    assert band[0] / REC["unit"] - 1e-12 <= a <= band[1] / REC["unit"] + 1e-12


@pytest.mark.parametrize("key", ["7", "9"])
def test_chambers(key):
    tab = REC["layouts"][key]
    chart, _, _, D, _, digest = acquire.chart(1)
    assert REC["archive_sha256"] == digest and REC["manifest_sha256"] == acquire.PINS[0]
    g = nx.Graph(chart.seams)
    assert list(chart.owners) == list(range(80))
    path = np.linalg.pinv(D.toarray())
    probe = list(chart.seams).index((0, 4))
    prices = []
    for sector, case in enumerate(["neutral", "positive"]):
        virtual = []
        x = []
        y = []
        for idx in product(range(3), repeat=4):
            word = np.ones(9)
            for t in range(3):
                word[3 * t + idx[t]] = -3 if ((idx[3] == t) == bool(sector)) else 0
            body = np.zeros(80)
            body[tab["core"]] = word
            partner = np.zeros(80)
            mark = set(tab["core"])
            for v, (a, b) in zip(word, REC["cells"], strict=True):
                h = b if v == 1 else a
                region = {h, *g[h]}
                assert len(region) == 4 and not region & mark
                mark |= region
                if v == 1:
                    partner[b] = -3
                    partner[sorted(set(g[b]) - {a})] = 1
                else:
                    partner[a] = 0 if v == -3 else -3
                    partner[list(g[a])] = 1
                assert partner[list(region)].sum() == -v
            assert len(mark) == 45
            assert body.sum() == 3 * sector and partner.sum() == -3 * sector
            bare = np.zeros(80)
            bare[[a for a, _ in REC["cells"]]] = -word
            virtual.append(bare @ path.T)
            for z in (-5, 5):
                # An additive cost six per stock plus charge offset.
                wa = 54 + z * body.sum() / 3
                wb = 216 + z * partner.sum() / 3
                assert wa + wb == 270 and wa == 54 + sector * z
            x.append(body @ path.T)
            y.append(partner @ path.T)
        x, y = np.array(x), np.array(y)
        grid = ((x[:, None, :] + y[None, :, :]) ** 2).sum(axis=2) / 18
        virtual = np.asarray(virtual)
        corrected = ((x[:, None, :] + virtual[None, :, :]) ** 2).sum(axis=2) / 18
        np.testing.assert_allclose(
            grid - corrected, float(F(tab[case]["stars"])), atol=1e-12, rtol=0
        )
        prices.append(grid)
        check(grid.trace() / 81, tab[case]["matched"])
        i, j = tab[case]["held"]["pair"]
        check(x[i, probe] + y[j, probe], tab[case]["held"]["reading"])
        check(x[0, probe] + y[0, probe], tab[case]["held"]["first"])
        check((x[0, probe] + y[0, probe]) / 3, tab[case]["held"]["exchange_difference"])
        # Optimize over continuous weights instead of permutations.
        A = vstack([kron(eye(81), np.ones((1, 81))), kron(np.ones((1, 81)), eye(81))])
        for signed, which in [(1, "least"), (-1, "largest")]:
            res = linprog(signed * grid.ravel(), A_eq=A, b_eq=np.ones(162))
            assert res.success
            p = tab[case][which + "_perm"]
            cost = grid[np.arange(81), p].mean()
            assert abs(cost - signed * res.fun / 81) < 1e-9
            check(cost, tab[case][which])
    for kind, delta in [
        ("independent", prices[0].mean() - prices[1].mean()),
        ("matched", np.trace(prices[0] - prices[1]) / 81),
    ]:
        check(delta, tab[kind]["whole"])
        check(delta + float(F(1, 3)), tab[kind]["corrected"])
