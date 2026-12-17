"""Check the native response, path average, independent reconstruction and refusals."""

import json
from copy import deepcopy
from itertools import combinations, pairwise

import networkx as nx
import numpy as np
import pytest

from . import flight, network, registration
from . import turn_records as launch
from . import turn_survey as read


def sample():
    return json.loads(read.DATA.read_bytes())


def test_all_port_pairs_both_orders():
    # Independent spatial comparison via the twelve-cell slow eigenband.
    v = registration.eigenframe()
    p = flight.spectrum()
    normal = np.array([np.trace(x @ p.conj(), axis1=-2, axis2=-1) for x in p])
    expected = np.einsum("aij,bji->ab", p, p).real - normal.real
    np.testing.assert_allclose(expected, v @ v.T, atol=2e-13)
    for rev in (False, True):
        k = launch.kernel(rev)
        np.testing.assert_allclose(k.sum(axis=-1), 1, atol=1e-14)
        assert np.min(k) >= 0
        np.testing.assert_allclose(
            read.SCALE * (k[:, :, 2] - k[:, :, 0]), expected, rtol=0, atol=1e-13
        )
    # Throw away the first pulse. The saved bit is independent of that sign.
    isolated = launch.kernel().copy()
    isolated = (isolated + isolated[:, :, ::-1]) / 2
    assert np.all(isolated[:, :, 0] == isolated[:, :, 2])


def test_uniform_tree_and_shared_path_on_a_circuit():
    # Exhaust every spanning tree. Avoid any assumption of independent
    # edges within a path or enumeration by a particular walk algorithm.
    links = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]
    ports = [(1, 2), (0, 10), (8, 1), (2, 3), (8, 0)]
    b = np.zeros((len(links), 4))
    for k, (a, c) in enumerate(links):
        b[k, a], b[k, c] = -1, 1
    tips = registration.eigenframe()[np.array(ports)]
    turns = (tips[:, 0] - tips[:, 1]) / 2
    paths = []
    for subset in combinations(links, 3):
        g = nx.Graph(subset)
        if len(g) < 4 or not nx.is_tree(g):
            continue
        y = np.zeros(5)
        for a, c in pairwise(nx.shortest_path(g, 1, 2)):
            y[links.index(tuple(sorted((a, c))))] = np.sign(c - a)
        paths.append(y)
    assert len(paths) == 8
    paths = np.array(paths)
    f = np.linalg.lstsq(b.T, [0, -1, 1, 0], rcond=None)[0]
    np.testing.assert_allclose(paths.mean(axis=0), f, atol=1e-14)
    x = paths @ turns
    joint = x @ x.T
    q = launch.pair_distribution(launch.kernel(True), ports, f)
    np.testing.assert_allclose(
        (q[2] - q[0]) * read.SCALE * sum(abs(f)) ** 2, joint.mean(), atol=2e-13
    )
    rho = f[2]
    lower = rho / (1 - rho) * np.linalg.norm(turns[2] - x.mean(axis=0)) ** 2
    assert joint.trace() / len(x) - joint.mean() >= lower - 1e-13 > 1e-3


def test_whole_component_and_reserved_ranges():
    data = sample()
    names, graph, ports, _ = registration.source(2)
    assert names == data["source"]
    assert sorted(map(tuple, data["arcs"])) == sorted(
        (i, j) for i in graph for j in graph[i]
    )
    assert set(data) == {"source", "scope", "arcs", "teams"}
    v = registration.eigenframe()
    signed = np.array([v[ports[tuple(e)][0]] for e in data["arcs"]])
    layout = read.circuit(data["arcs"])
    for h in ("152", "153"):
        row = data["teams"][h]
        assert set(row) == {
            "home",
            "references",
            "seed",
            "longest_one_way",
            "outcomes",
            "held",
        }
        depth = launch.transfer(graph, int(h))
        assert max(depth.values()) == row["longest_one_way"]
        x, u, _, results = read.decode(row, layout)
        # Entire Gram, including the unmeasured pairs, checked against the
        # independent eigenvectors. Coordinates need not coincide.
        np.testing.assert_allclose(u @ u.T, signed @ signed.T, rtol=0, atol=1e-12)
        assert results["rank_without_alphabet"]["lower"] > 0.0039
        assert results["range_count"] == 50086 and results["minimum"] > 0.024
        assert max(t["fraction"] for t in results["direct"]) < 0.19
        t = results["direct"][-1]
        assert t["pair"] == [0, 16]
        assert (
            t["prediction"] + t["one_tree_excess_lower"]
            > 0.713
            > t["reading"] + t["radius"]
        )
        # Fit with no route average explicitly present. Give every
        # oriented gateway the same residual weight.
        e = layout[0]
        d = np.array([signed[e[a, c]] - signed[e[c, a]] for a, c in layout[2]]) / 2
        y = np.linalg.lstsq(layout[3], d, rcond=None)[0]
        np.testing.assert_allclose(read.pdist(x), read.pdist(y), atol=1e-11)
    with pytest.raises(ValueError, match="Incomplete"):
        read.circuit(data["arcs"][:-1])


def test_relabel_and_controls():
    data = sample()
    g = read.circuit(data["arcs"])
    ref = data["teams"]["152"]
    # Shuffle all rows, including the three reference records.
    perm = np.random.default_rng(188).permutation(len(g[0]))
    g2 = read.circuit([data["arcs"][i] for i in perm])
    mix = deepcopy(ref)
    mix["outcomes"] = [ref["outcomes"][i] for i in perm]
    mix["references"] = ref["references"][::-1]
    mix["outcomes"] = [row[::-1] for row in mix["outcomes"]]
    np.testing.assert_allclose(
        read.pdist(read.decode(mix, g2)[0]),
        read.pdist(read.decode(ref, g)[0]),
        atol=1e-11,
    )
    bad = deepcopy(ref)
    bad["outcomes"][7][0] = [0, 8192, 0]
    with pytest.raises(ValueError, match="unresolved"):
        read.decode(bad, g)
    bad = deepcopy(ref)
    bad["held"][0][3:] = bad["held"][0][3:][::-1]
    with pytest.raises(ValueError, match="Reserved"):
        read.decode(bad, g)
    bad = deepcopy(ref)
    i = g[0][152, 288]
    bad["outcomes"][i] = [row[::-1] for row in bad["outcomes"][i]]
    with pytest.raises(ValueError, match="Reserved"):
        read.decode(bad, g)


def test_same_chart_and_two_motion_histories():
    new = read.make()
    archived = json.loads((read.HERE / "turn_survey.json").read_bytes())
    for key in ("source", "records_sha256", "motion_sha256", "field_sha256"):
        assert new[key] == archived[key]
    assert max(new["field_range_discrepancies"]) < 2e-10
    assert new["match"]["position_error"] < 1e-10
    assert new["match"]["range_error"] < 1e-10
    assert new["match"]["wrong_turn"] > 10
    assert new["motion"]["position_error"] < 1e-9
    assert new["motion"]["velocity_error"] < 1e-9
    assert new["motion"]["sweeps"] == [0, 1, 3, 4]
    for a, d in zip(new["home_records"], archived["home_records"], strict=True):
        np.testing.assert_allclose(a["guide"], d["guide"], atol=1e-10)
        np.testing.assert_allclose(a["widths"], d["widths"], atol=1e-10)
        np.testing.assert_allclose(
            [t["prediction"] for t in a["direct"]],
            [t["prediction"] for t in d["direct"]],
            atol=1e-10,
        )
    pilot = network.read()["levels"][1]
    assert new["source"]["manifest_sha256"] == pilot["manifest_sha256"]
