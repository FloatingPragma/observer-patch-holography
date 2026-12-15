"""Check support, terminal classes, exact cut costs and native B2 filtering."""

from itertools import product
import json
from math import sqrt

import numpy as np
from scipy.sparse.csgraph import connected_components

from . import peak_credit as pc

DATA = json.loads(pc.OUT.read_bytes())


def test_reachable_endings_and_integer_bounds():
    homes, links, front = pc.scan()
    slots = pc.g.first.d.launch.n.chart()[1]
    _, _, counts = pc.idle.packed.cone(slots)
    assert DATA["holders"] == homes[438:]
    assert DATA["candidate_counts"] == [0, *counts]
    assert counts == [0] * 23 + [41, 85, 85]
    assert links[26] == ()
    # Independent price by rank, without subtraction of nearly equal prefixes.
    cheap = {8: set(), 23: set(), 24: set()}
    for loc in front[26]:
        if loc[3] - loc[2] < 3 or loc[6] - loc[5] < 3:
            continue
        for neutral, i, j, k in product(range(3), repeat=4):
            body = [1] * 9
            for t, pos in enumerate((i, j, k)):
                body[3 * t + pos] = 4 if t == neutral else 5
            flux = cost = 0
            for code, s, stop in zip(body, loc, (*loc[1:], 455), strict=True):
                flux += {1: 1, 4: 0, 5: -3}[code]
                cost += flux**2 * (stop - s)
            assert flux == 0 and cost >= 16
            if cost == 16:
                w = pc.g.word(loc, body)
                mark = (
                    24
                    if loc == pc.g.END
                    else (23 if loc[-1] == 454 or w[5] == 5 else 8)
                )
                cheap[mark].add(w)
    assert [len(v) for v in cheap.values()] == [4, 8, 4]
    for row in DATA["N"]:
        n = row["mark"]
        assert pc.guards(cheap[n], n, links, front) == row
        assert row["lower_numerator"] * 100 > (1698 if n == 24 else 1697) * 672
    assert all(DATA["P"][i]["lower_numerator"] * 100 > 3198 * 672 for i in ("24", "30"))


def test_native_b2_projectors():
    panel, _ = pc.idle.packed.t.f.panel("P")
    h = panel.generator([1, 5, 7]).tocsr() * 108
    costs = np.array([pc.g.price((0,) * 8 + tuple(row)) for row in panel.data[0]])
    n, labels = connected_components(h, directed=False)
    rng = np.random.default_rng(455)
    x = rng.normal(size=(h.shape[0], 2)) + 1j * rng.normal(size=(h.shape[0], 2))
    controls = {k: np.zeros_like(x) for k in (29.75, 31.98)}
    for group in range(n):
        a = np.flatnonzero(labels == group)
        price, u = np.linalg.eigh(h[a][:, a].toarray())
        # Restore the two omitted nine-unit cuts.
        price += 18
        for k, out in controls.items():
            assert abs(price - k).min() > 0.005
            y = u[:, price < k]
            out[a] = y @ (y.conj().T @ x[a])
    for k, out in controls.items():
        low = pc.filter_b(panel, costs, x.reshape(-1, 5, 2), k)
        np.testing.assert_allclose(low.reshape(x.shape), out, atol=2e-11, rtol=0)


def test_receipt_and_observable_control():
    r = json.loads(json.dumps(pc.report()))
    controls = r.pop("control")
    assert r == {k: v for k, v in DATA.items() if k != "control"}
    for k, v in controls.items():
        ref = DATA["control"][k]
        assert abs(ref["frobenius"] - v["frobenius"]) < 1e-10
        assert v["frobenius"] < 0.000101
        np.testing.assert_allclose(
            v["joint_at_1e18"], ref["joint_at_1e18"], rtol=0, atol=10
        )
        for z in v["joint_at_1e18"]:
            assert (sqrt(z / 1e18 - 1e-14) - 0.000101 * 1e-5) ** 2 > 3.9e-11
