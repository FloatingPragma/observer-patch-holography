"""Independent local energy and sign tests on the charged-loop preparations."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile import (
    matched as t,
)

m = t.m


def test_direct_field_cost():
    # Native exchange by exchange, including overlaps of the access paths.
    edges, J, start = t.field_panel(192)
    index = {e: i for i, e in enumerate(edges)}
    paths = t.detours()
    visibility = t.j.light.V ** (m.CHARGE**2)
    w = t.j.prep()[1]["weight"]
    for order in (*t.CONTROL, *t.j.CONTROL, m.TRACKS):
        for seq in t.sequence(order):
            target = t.field_work(seq, J, start, w, visibility)
            for side in (0, 1):
                flux = np.zeros(len(edges), int)
                present = m.INVENTORY.copy()
                price = 0
                for i in seq:
                    for step in (0, 1):
                        route = paths[2 * i + step][side]
                        assert present[route[0]] == m.INVENTORY[m.START[i]]
                        assert present.get(route[-1], 4) == 4
                        before = flux.copy()
                        for k in [0, 1, 2, 3, 4, 3, 2, 1, 0]:
                            x, y = route[k : k + 2]
                            assert y in m.paths.k.neighbours(x)
                            if x > y:
                                x, y = y, x
                            e = index[(x, y)]
                            s = m.paths.swap_term(
                                present.get(x, 4), present.get(y, 4), int(flux[e])
                            )
                            present[x], present[y] = s.left, s.right
                            flux[e] = s.flux
                        np.testing.assert_array_equal(
                            flux - before, J[2 * i + step, side]
                        )
                        prob = w if step else w / visibility[i] ** 2
                        price += (
                            prob
                            * ((start + flux) @ (start + flux) - start @ start)
                            / 108
                        )
                final = {z: a for z, a in present.items() if a != 4}
                assert final == {(x, y + 3): a for (x, y), a in m.INVENTORY.items()}
                np.testing.assert_allclose(price, target[side], rtol=0, atol=2e-14)


def test_minimum_gradient():
    # Reconstruct the isolated minimum independently by solving a periodic
    # owner Poisson problem with the mean fixed, then compare every used edge.
    from scipy import sparse as sp
    from scipy.sparse.linalg import spsolve

    n = 24

    def row(x):
        i, j = x
        return 2 * ((i // 3 % n) * n + j // 3 % n) + i % 3 - 1

    sites = [(3 * x + d, 3 * y + d) for x in range(n) for y in range(n) for d in (1, 2)]
    lap = sp.lil_matrix((len(sites), len(sites)))
    for u in sites:
        lap[row(u), row(u)] = 3
        for v in m.paths.k.neighbours(u):
            lap[row(u), row(v)] = -1
    Q = np.zeros(len(sites))
    Q[list(map(row, m.START))] = m.CHARGE
    lap[0, 0] += 1
    potential = spsolve(lap.tocsr(), Q)
    edges, _, E0 = t.field_panel(n)
    np.testing.assert_allclose(
        E0,
        [potential[row(x)] - potential[row(y)] for x, y in edges],
        rtol=0,
        atol=2e-14,
    )


def test_matching():
    _, cal = t.prepare()
    np.testing.assert_allclose(
        cal["opening"], t.j.prep()[1]["work"], rtol=0, atol=2e-14
    )
    np.testing.assert_allclose(*cal["field"], rtol=0, atol=2e-14)
    assert cal["previous_field"] - cal["field"][0] > 0.04
    assert min(cal["fractions"]) > 0.01
    assert cal["moments"][0] < -3 and cal["moments"][1] > 0.24
    assert cal["minimum_slack"] > -2e-12


def test_receipts():
    data = json.loads((m.HERE / "matched.json").read_text())
    current = json.loads((m.HERE / "joint.json").read_text())
    control = json.loads((m.HERE / "held.json").read_text())
    trials = data["trials"]
    assert len(trials) == 8
    for saved in current["trials"]:
        for i, r in enumerate((saved["r"], 5 * saved["r"] // 4)):
            (match,) = [
                p for p in trials if p["radius"] == r and p["width"] == saved["width"]
            ]
            np.testing.assert_allclose(
                match["summed"][0], saved["centre"][i][0], rtol=1e-9, atol=1e-19
            )
    post = data["post_hoc"]
    np.testing.assert_allclose(
        post["summed"][0], control["observed"][0], rtol=1e-9, atol=1e-19
    )
    for row in [*trials, post]:
        assert row["summed"][0] < 0 < row["summed"][1]
        assert max(row["fixed_min"]) < 0 < min(row["fixed_max"])
        np.testing.assert_allclose(
            row["per_trial"], np.array(row["summed"]) / row["ages"], rtol=1e-14, atol=0
        )
