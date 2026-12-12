"""Independent checks from terminal cuts, incidence and occupied records."""

from itertools import combinations
import json

import networkx as nx
import numpy as np
import pytest

from . import study as s


@pytest.fixture(scope="module")
def records():
    return json.loads((s.HERE / "result.json").read_text())


@pytest.fixture(scope="module")
def graph():
    _, g, *_ = s.drive.setup(False)
    return g


def test_all_winning_prices(records, graph):
    g = graph
    d = nx.incidence_matrix(g, nodelist=list(range(80)), oriented=True).toarray()
    inv = np.linalg.pinv(d)
    tab = records["stationary"]
    assert tab["placements_per_sign"] == 4_521_579_975
    for side, weak in [("neutral", (-3, -3, 0, 0)), ("positive", (0, 0, -3, -3))]:
        for case in tab[side]:
            for k, rec in enumerate(case["components"], 1):
                if rec is None:
                    continue
                q = np.zeros(80)
                sites = []
                for i, (a, b, c) in enumerate(rec["groups_weak_first"]):
                    assert nx.is_connected(g.subgraph([a, b, c]))
                    q[[a, b, c]] = [weak[i], 1, 1]
                    sites.extend((a, b, c))
                p = rec["probe"]
                assert nx.number_connected_components(g.subgraph(sites)) == k
                assert (
                    min(nx.shortest_path_length(g, p, u) for u in sites)
                    == rec["distance"]
                    >= case["min_steps"]
                )
                q[p] = weak[3]
                e = inv @ q
                assert np.linalg.norm(d @ e - q) < 1e-12
                assert abs(e @ e / 18 - rec["work"]) < 1e-12
    a, b = tab["neutral"][1], tab["positive"][1]
    assert a["same_probe"] == [80, 0, 0]
    assert b["same_probe"] == [1, 19, 60]
    assert b["components"][0]["numerator"] == b["components"][1]["numerator"]
    assert a["components"][1]["work"] > 13 / 36


def test_independent_neutral_count(records, graph):
    g = graph
    count = pinned = 0
    for x, y in combinations(g, 2):
        c = set(g[x]) | set(g[y])
        if len(c | {x, y}) != 8:
            continue
        # Choose two tips out of each star for the lower groups.
        for a in g[x]:
            for b in g[y]:
                for u in (set(g[a]) | set(g[b])) - (c | {x, y}):
                    if not nx.is_connected(g.subgraph([a, b, u])):
                        continue
                    count += 1
                    if set(g[u]) <= c:
                        pinned += 1
    assert count == records["neutral"]["groupings"] == 460
    assert pinned == records["neutral"]["pinned"] == 44
    assert records["neutral"]["both_behaviours"] == 19


def test_controller_on_directed_edges(records, graph):
    g = graph
    n = records["neutral"]
    for record, begin, peak in [
        (n["pinned_exit"], n["pinned_launch"], 7),
        (n["unlocked_exit"], n["unlocked_launch"], 6),
        (records["transfer"], n["pinned_launch"], 80),
    ]:
        occupied = list(begin)
        e = np.zeros((80, 80), int)
        for i in [0, 9]:
            for j in g[i]:
                e[i, j], e[j, i] = -1, 1
        work = [6]
        for (a, b), reading in zip(
            record["edges"], record["work_times_18_and_parts"], strict=True
        ):
            assert g.has_edge(a, b) and 38 not in (a, b)
            occupied = [b if i == a else a if i == b else i for i in occupied]
            q = np.zeros(80, int)
            q[occupied] = s.CHARGE
            delta = q - e.sum(axis=1)
            e[a, b] += delta[a]
            e[b, a] += delta[b]
            assert np.array_equal(e.sum(axis=1), q) and np.array_equal(e, -e.T)
            work.append(int((e * e).sum() // 2))
            assert reading == [
                work[-1],
                nx.number_connected_components(g.subgraph(occupied)),
            ]
        assert occupied == record["final_slots"] and work[-1] == 6 and max(work) == peak
    assert not set(occupied) & set(n["pinned_launch"])
    assert all(nx.is_connected(g.subgraph(occupied[k : k + 3])) for k in [0, 3, 6])


def test_first_move_without_tags(records, graph):
    n = records["neutral"]
    q = np.zeros(80, int)
    q[n["pinned_launch"]] = s.CHARGE
    costs = []
    for a, b in graph.edges:
        if q[a] == q[b]:
            continue
        x = int(q[b] - q[a])
        e = int(q[b] == -3) - int(q[a] == -3)
        costs.append((x + e) ** 2 - e * e)
    assert min(costs) == 1 and set(graph[8]) == {4, 11}
    assert n["pinned_exit"]["final_flux"] == n["unlocked_exit"]["final_flux"]
    assert n["unlocked_exit"]["work_times_18_and_parts"] == [[6, 3]]


def test_calibration_and_exterior_observer(records, graph):
    h = np.linalg.pinv(nx.laplacian_matrix(graph, nodelist=list(range(80))).toarray())
    w, i, j = min(
        (h[i, i] + h[j, j] - 2 * h[i, j], i, j) for i, j in combinations(range(80), 2)
    )
    assert records["dipole"]["sites"] == [i, j] == [37, 78]
    assert abs(w / 18 - records["dipole"]["excess"]) < 1e-12
    bills = []
    for name in ["neutral", "positive"]:
        for z in records["stationary"][name][0]["components"][:2]:
            q = np.zeros(80)
            q[sum(z["groups_weak_first"], [])] = (
                s.CHARGE if name == "neutral" else [0, 1, 1, 0, 1, 1, -3, 1, 1]
            )
            q[z["probe"]] = -q.sum()
            q[[77, 19, 45, 71]] = [1, 1, 1, -3]
            v = h @ q
            bills.append((1 + 2 * (v[79] - v[77])) / 18)
    assert np.allclose(bills, records["visitor"]["bills"], atol=1e-12, rtol=0)
    assert abs(bills[1] - bills[0] - 0.01267287999762933) < 1e-12
