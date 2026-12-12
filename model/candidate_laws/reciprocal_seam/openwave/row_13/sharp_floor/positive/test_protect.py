"""Independent projection and all fifteen terminal colour comparisons."""

from itertools import permutations, combinations, pairwise
import json
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.sharp_floor.positive import (
    protect as p,
)

R = json.loads((p.HERE / "result.json").read_bytes())


def test_replay():
    assert R == p.run()


def test_peak_prices():
    chart, c, area, div, _, _ = p.acquire.chart(1)
    q = np.zeros(80)
    q[list(p.TIPS)] = 1
    q[[71, 39]] = -3
    D = div.toarray()
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    assert abs(e @ e / 18 - R["initial"]) < 1e-13
    margins = {}
    for j, (u, v) in enumerate(chart.seams):
        if q[u] != q[v]:
            f = e.copy()
            f[j] += q[v] - q[u]
            margins[u, v] = (f @ f - e @ e) / 18
    assert len(margins) == len(R["moves"])
    for num, u, v, delta in R["moves"]:
        assert delta == q[v] - q[u]
        assert abs(int(num) / int(R["denominator"]) - margins[u, v]) < 1e-13
    assert 0.00822 < min(margins.values()) < 0.00823
    # In the accepted history both native strict currents vanish.
    # Sharp carrier arithmetic alone determines every preparatory work.
    peak = e @ e
    f = e.copy()
    for word in ["before", "after"]:
        for u, v in R["preparation"][word]:
            k = chart.seams.index(tuple(sorted([u, v])))
            f[k] += (q[v] - q[u]) * (1 if u < v else -1)
            q[u], q[v] = q[v], q[u]
            np.testing.assert_allclose(D @ f, q, atol=1e-12)
            peak = max(peak, f @ f)
        if word == "before":
            phi = -(c.T @ f) / 3
            assert np.linalg.norm(phi / area) > 0.1
    np.testing.assert_allclose(f, e, atol=1e-12)
    assert abs(peak / 18 - R["preparation"]["peak"]["LL"]) < 1e-12


def test_identity():
    chart, *_ = p.acquire.chart(1)
    g = nx.Graph(chart.seams)
    colours = p.colour_arms()[0]
    certain = []
    for i, j in combinations(range(6), 2):
        a, b = p.TIPS[i], p.TIPS[j]
        swaps = list(pairwise(nx.shortest_path(g, a, b)))
        swaps += swaps[-2::-1]
        summed = 0
        for w, amp in colours.items():
            x = [0] * 80
            x[30] = x[49] = 4
            x[39] = x[71] = 5
            for tip, label in zip(p.TIPS, w, strict=True):
                x[tip] = label
            expect = x.copy()
            expect[a], expect[b] = x[b], x[a]
            shift = np.zeros(105)
            for u, v in swaps:
                op = p.swap_term(x[u], x[v])
                x[u], x[v] = op.left, op.right
                shift[chart.seams.index(tuple(sorted((u, v))))] += op.flux * (
                    1 if u < v else -1
                )
            assert x == expect and not shift.any()
            summed += amp * colours.get(tuple(x[t] for t in p.TIPS), 0)
        assert summed in [-48, 0]
        if summed == -48:
            certain.append((a, b))
    assert certain == [(31, 69), (46, 51), (34, 68)]
    matches = [
        w
        for w in permutations((30, 49, 71))
        if all(
            nx.is_connected(g.subgraph((u, a, b)))
            for u, (a, b) in zip(w, certain, strict=True)
        )
    ]
    assert matches == [(30, 49, 71)]
