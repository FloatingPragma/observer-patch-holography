"""Direct material partners, independent ground and calibration graph controls."""

from collections import Counter
from fractions import Fraction as F
import json
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_14.common_origin import clock
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_source import (
    measure as native,
)
from model.candidate_laws.reciprocal_seam.electric import (
    repair_terms,
    swap_term,
    CHARGE_THIRDS,
)

DATA = json.loads((clock.HERE / "result.json").read_bytes())


def test_run():
    assert DATA == clock.run()


def test_material_counterparts():
    _, g = clock.support.source()

    def block(t):
        r = dict(left=t.left, right=t.right, changeThirds=t.flux)
        if t.collar:
            r.update(
                coin=t.collar[0],
                collar=t.collar[1],
                amplitudeHalves=int(2 * t.amplitude),
            )
        return r

    terms = dict(
        repair={6: {0: list(map(block, repair_terms(6, 0)))}},
        exchange=[[[block(swap_term(i, j))] for j in range(7)] for i in range(7)],
    )
    box = native.Direct(g, native.Meter(g), terms, native.HOST, (0, 9))
    signed = native.build(box)
    amps = {tuple(x[i] for i in native.MARKED): v for (x, _, _), v in signed.items()}
    assert len(amps) == 7776
    count = Counter()
    for x, value in amps.items():
        assert native.norm(value) == 3
        if x[-1] != 4:
            continue
        for j in range(9):
            if x[j] != 5:
                continue
            y = list(x)
            y[j], y[-1] = 4, 5
            assert tuple(y) in amps
            count[tuple(CHARGE_THIRDS[u] for u in x), j] += 1
    assert len(count) == 162 and set(count.values()) == {48}


def test_prices_and_aliases():
    _, g = clock.support.source()
    L = nx.laplacian_matrix(g, nodelist=range(80)).toarray().astype(float)
    G = np.linalg.pinv(L, hermitian=True)
    T = nx.Graph()
    for t in DATA["standards"]:
        a, b = t["link"]
        T.add_edge(a, b)
        q = np.zeros(80)
        q[DATA["guards"]] = 1
        q[a] = -3
        price = ((G[a] - G[b]) @ q) / 3 + 0.5
        recovered = -6 * np.angle(
            (2 * t["cos_plus"] - 1) + 1j * (2 * t["sin_plus"] - 1)
        )
        assert abs(price - recovered) < 1e-9
    assert nx.is_tree(T)
    for name in ("port9", "port7"):
        r = DATA[name]
        sites = r["sites"]
        x, y = (np.array(list(clock.support.sharp_words(k))) for k in (0, 1))
        w = G[np.ix_(sites, sites)] / 18
        exact = (np.trace(x @ w @ x.T) - np.trace(y @ w @ y.T)) / 81
        assert abs(exact - float(F(r["mean_n_minus_p"]))) < 1e-12
        ids = np.argwhere((x[:, None, :] != y[None, :, :]).sum(axis=-1) == 2)
        assert len(ids) == 162
        differences = np.array([x[i] - y[j] for i, j in ids])
        values = np.array([x[i] @ w @ x[i] - y[j] @ w @ y[j] for i, j in ids])
        assert abs(values.mean() - exact) < 1e-13
        assert sum(values > 0) == r["positive"]
        # Removing any tree edge allows a constant voltage on one branch.
        for u, v in T.edges:
            t = T.copy()
            t.remove_edge(u, v)
            island = set(t) - nx.node_connected_component(t, sites[-1])
            bias = np.array([int(i in island) for i in sites])
            assert np.allclose((differences @ bias).mean() / 3, -len(island) / 9)
        assert (differences @ np.ones(10) == 0).all()
        for key in ("reference", "one_site", "wrapped"):
            z = r["clock"][key]
            assert abs(exact - z["corrected_mean"]) < 1e-6
        assert r["clock"]["one_site"]["raw_mean"] * exact < 0
        u, v = sites.index(6), sites.index(7)
        diff = np.mean(x[:, u] * x[:, v] - y[:, u] * y[:, v])
        assert abs(exact + 0.02 * diff - r["clock"]["pair_control"]) < 1e-6
        # Even per-stock nonnegativity leaves two rest assignments.
        for sign in (-1, 1):
            rate = sign / 4
            assert all(1 + rate * q / 3 >= 0 for q in CHARGE_THIRDS)
            assert (exact - rate) * sign < 0
