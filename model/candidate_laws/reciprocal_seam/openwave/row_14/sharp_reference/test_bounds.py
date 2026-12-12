"""Independent raw-flux and constrained minimization checks."""

from fractions import Fraction as F
import json

import networkx as nx
import numpy as np
import pytest
from scipy.optimize import minimize

from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_14.sharp_reference import bounds

REC = json.loads((bounds.HERE / "result.json").read_bytes())
UNIT = REC["unit"]
N = [0, 3, 16, 9, 6, 37, 8, 4, 11]
P = [30, 31, 69, 49, 46, 51, 71, 34, 68]


def test_replay():
    assert bounds.run() == REC


@pytest.fixture(scope="module")
def experiment():
    data, g = support.source()
    assert data["level1_manifest_sha256"] == REC["manifest_sha256"]
    edges = sorted(g.edges)
    D = -nx.incidence_matrix(
        g, nodelist=range(80), edgelist=edges, oriented=True
    ).toarray()
    return g, edges, D, np.linalg.pinv(D).T


def check(x, recorded):
    assert abs(x - recorded / UNIT) < 1e-9


def test_prices(experiment):
    g, edges, D, T = experiment
    for core, key, labels in [
        (N, "neutral", [-3, 1, 1, -3, 1, 1, 0, 1, 1]),
        (P, "positive", [0, 1, 1, 0, 1, 1, -3, 1, 1]),
    ]:
        profile = REC["profiles"][key]
        q = np.zeros(80)
        q[core] = labels
        q[39] = -q.sum()
        e = q @ T
        field = np.zeros(105)
        for i, j, delta, cost in profile["bills"]:
            h = edges.index((i, j))
            field[h] = (18 * cost / UNIT - delta**2) / (2 * delta)
            assert abs(field[h] - e[h]) < 1e-11
            assert delta == (1 if (i, j) == (34, 68) else q[j] - q[i])
        np.testing.assert_allclose((D @ field)[core], labels, atol=2e-11)
        for center in ["upper", "median"]:
            d = nx.single_source_shortest_path_length(g, profile[center])
            charges = [
                sum(q[j] for j in core if d[j] == k)
                for k in range(max(d[j] for j in core) + 1)
            ]
            assert charges == profile[center + "_shells"]
        if core == N:
            assert abs(e @ e / 18 - float(F(REC["neutral"]))) < 1e-10
            assert (
                max(
                    abs(e[h])
                    for h, (i, j) in enumerate(edges)
                    if i not in N or j not in N
                )
                < 1e-10
            )
            continue
        check(e @ e / 18, REC["positive_with_probe"])
        for s, entry in REC["selected"].items():
            i = int(s)
            path = min(nx.all_shortest_paths(g, 39, i))
            f = e.copy()
            for u, v in zip(path[:-1], path[1:], strict=True):
                f += (q[i] + 3) * D[u] * (D[v] != 0)
            check(f @ f / 18, entry["whole"])
            grad = D @ f @ T
            check(grad @ grad / 18, entry["stationary"])
            assert (f - grad) @ (f - grad) > 1
        h = edges.index((34, 35))
        check(e[h], REC["held"]["drop"])
        check((1 - 2 * e[h]) / 18, REC["held"]["price"])


@pytest.mark.parametrize("r", range(1, 6))
def test_optima(experiment, r):
    g, _, D, T = experiment
    row = REC["references"][r - 1]
    x = np.zeros(80)
    x[P] = [0, 1, 1, 0, 1, 1, -3, 1, 1]
    dist = nx.multi_source_dijkstra_path_length(g, P)
    J = np.array([i for i in range(80) if dist[i] >= r])
    S = np.array([i for i in range(80) if dist[i] < r])
    # Solve in the node-potential metric, without the recorded support sets.
    G = T @ T.T
    C = G[np.ix_(J, J)]
    H = G[:, J]

    def fun(w):
        return w[:-1] @ C @ w[:-1] - (x @ H) @ w[:-1] + w[-1]

    def jac(w):
        return np.r_[2 * C @ w[:-1] - x @ H, 1]

    def eq(w):
        return w[:-1].sum() - 1

    def slack(w):
        return w[-1] + np.diag(G) / 2 - H @ w[:-1]

    result = minimize(
        fun,
        np.r_[np.ones(len(J)) / len(J), 0],
        jac=jac,
        method="SLSQP",
        bounds=[(0, None)] * len(J) + [(None, None)],
        constraints=[
            dict(type="eq", fun=eq, jac=lambda w: np.r_[np.ones(len(J)), 0]),
            dict(
                type="ineq", fun=slack, jac=lambda w: np.column_stack((-H, np.ones(80)))
            ),
        ],
        options=dict(ftol=1e-11, maxiter=300),
    )
    assert result.success
    check((x @ G @ x + 6 * result.fun) / 18, row["minimum"])
    assert (row["minimum"] / UNIT > 1 / 3) == (r >= 4)
    station = x @ T - 3 * T[J]
    costs = (station**2).sum(1) / 18
    check(costs.max(), row["maximum"])
    assert J[costs.argmax()] == row["maximum_station"]
    # Independent least-squares projection onto the interior cuts.
    B = D[S]
    u = np.linalg.lstsq(B, x[S], rcond=None)[0]
    check(u @ u / 18, row["field_only_min"])
    f = x @ T - 3 * T[34]
    y = np.linalg.lstsq(B, B @ f, rcond=None)[0]
    v = u - (f - y) / 2
    check(v @ v / 18 - (v - f) @ (v - f) / 54, row["one_colour_min"])
    # Check the rounded witness against every signed one-site account.
    p = np.zeros(80)
    p[row["shell"]] = np.array(row["weights"]) / UNIT
    k = row["minimum_offset"] / UNIT
    a = T - p @ T
    price = (a * a).sum(1) / 18
    assert min(price + k / 3) > -1e-10 and min(9 * price - k) > -1e-10
    check((x @ a) @ (x @ a) / 18 + k, row["minimum"])
    if r == 5:
        # An invisible positive load term allows either order under positivity
        # of total stock prices even with the same return.
        for z in [0, -1 / 3]:
            assert min(1 + price + z / 3) > 0 and min(1 + 9 * price - z) > 0
            assert 6 * (1 + z / 3) + 2 * (1 - z) + 2 == pytest.approx(10)
            assert ((x @ a) @ (x @ a) / 18 + z < 1 / 3) == (z < 0)
