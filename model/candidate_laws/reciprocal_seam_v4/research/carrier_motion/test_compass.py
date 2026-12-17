"""Independent checks of the two surveys, the circuit and the route controls."""

from itertools import combinations, pairwise, product
from math import atanh, pi, sqrt

import networkx as nx
import numpy as np
import pytest

from model.executable_model.carrier import CELL_SEAMS

from ... import charts
from . import compass_map as c
from . import compass_motion as track
from . import compass_source as src
from .registration import digest
from .test_motion import same, saved

M = c.M
EDGES = {
    "PK": 0,
    "PV": 1,
    "PW": 2,
    "WZ": 1,
    "VX": 0,
    "XT": 2,
    "VH": 2,
    "YT": 1,
    "WY": 0,
}
U = np.eye(3)
WORDS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [-1, 1, 0],
        [0, 1, -1],
        [-1, 0, 1],
        [0, -1, 1],
        [-1, 1, 1],
    ]
)
G = (1 + 1 / sqrt(5)) * np.eye(3) - np.ones((3, 3)) / sqrt(5)
D = WORDS[:, None] - WORDS
TARGET = ((D @ G) * D).sum(axis=2)


def blank():
    # Projectors from the spectrum of adjacency, independent of expm.
    A = np.zeros((12, 12))
    i, j = zip(*CELL_SEAMS, strict=True)
    A[i, j] = A[j, i] = 1
    I = np.eye(12)
    eig = [5, sqrt(5), -1, -sqrt(5)]
    proj = []
    for v in eig:
        p = I
        for w in eig:
            if v != w:
                p = p @ (A - w * I) / (v - w)
        proj.append(p)
    gate = sum(
        np.exp(-1j * pi * (5 - e) / 12) * p for e, p in zip(eig, proj, strict=True)
    )
    return A, proj, abs(gate) ** 2


def test_slow_response():
    A, p, bank = blank()
    assert [round(np.trace(z)) for z in p] == [1, 3, 5, 3]
    J = np.ones((12, 12)) / 12
    vals, axes = np.linalg.eigh(bank - J)
    assert 0.8196 < vals[-3] <= vals[-1] < 0.8197 and 0.6501 < vals[-4] < 0.6502
    assert abs(axes[:, -3:] @ axes[:, -3:].T - p[1]).max() < 1e-13
    # The test uses the scalar experiment alone before checking the
    # independently specified three-level port service.
    h = charts.booked_generators()[:, :3, :3]
    h = h - h.conj()
    assert abs(np.einsum("aij,bji->ab", h, h) / 2 - 4 * p[1]).max() < 1e-13
    for kind in ([0, 2, 8], [3, 1, 10]):
        assert abs(4 * p[1][np.ix_(kind, kind)] - G).max() < 1e-13
    raw = saved("compass_signals")
    assert raw["registration_sha256"] == digest(src.FILE)
    for team in raw["teams"].values():
        for rows in team["counts"].values():
            freq = np.array(rows) / c.N
            # Recover all four distance classes without port names.
            graph = nx.from_numpy_array((freq > 0.03) & (freq < 0.2))
            assert nx.is_isomorphic(graph, nx.from_numpy_array(A))
            radii = nx.floyd_warshall_numpy(graph).astype(int)
            table = [bank[0, 0], bank[0, 1], bank[0, 2], bank[0, 3]]
            assert A[0, 1] and abs(freq - np.array(table)[radii]).max() < c.CEP


def test_station_registration_and_guard():
    s = src.read()
    assert set(s["names"]) == set(M)
    assert [a + b for a, b, *_ in s["arms"]] == list(EDGES)
    assert s["field"]["owners"] == 83 and len(s["field"]["weights"]) == 9
    lookup = src.src.chart()
    for j, p, k, n, m in s["collar"]:
        assert lookup(s["guard"][0])[p] == (j, True)
        assert lookup(j)[k] == (s["guard"][0], True) and n == m > 0
    assert set(s["guard"]).isdisjoint(s["names"].values())


def test_field_every_aperture():
    s = src.read()["field"]
    D = np.diag(144 / 3 / np.array(s["weights"]))
    cols = {}
    for l, ports in s["bank"].items():
        order = (0, 2, 8) if "0" in ports else (3, 1, 10)
        eye = np.eye(9)
        cols[l] = np.stack([eye[i] - eye[j] for i, j in (ports[str(p)] for p in order)])
    full = set()
    for a, b in combinations(M, 2):
        t = cols[a] @ D @ cols[b].T
        assert np.array_equal(t, np.rint(t))
        t = t.astype(int)
        if np.linalg.matrix_rank(t) == 2:
            full.add(a + b)
        for i, j in product(range(3), repeat=2):
            sub = np.delete(np.delete(t, i, axis=0), j, axis=1)
            assert np.array_equal(c.complete((i, j, sub)), t)
        if a + b in EDGES:
            assert c.join(t) == c.join(t.T) == (EDGES[a + b], [0, 1, 2])
        # Distort all face weights and retain every tested match.
        other = cols[a] @ np.diag([1, 11, 7, 2, 4, 1, 8, 5, 6]) @ cols[b].T
        assert c.join(other) == c.join(t)
    assert full == set(EDGES) | {"KH"}


def test_reconstruct_and_reject():
    same(c.make(), saved("compass_forecast"))
    z = c.make()
    for l, t in z["surveys"].items():
        assert set(t["uncorroborated"]) == {"KH", "HK"}
        assert abs(t["squares"] - TARGET).max() < 0.000003
        assert (abs(t["squares"] - TARGET) <= np.array(t["bounds"])).all()
        assert all(v["rank"] == 3 for v in t["cells"].values())
        team = saved("compass_signals")["teams"][l]
        links, _ = c.correspond(team)
        f = links.copy()
        for a, b in ["KH", "HK"]:
            x = c.complete(team["pulses"]["KH"])
            f[a + b] = c.join(x if a == "K" else x.T)
        with pytest.raises(ValueError, match="closed route"):
            c.extend(l, f)
        f = links.copy()
        i, perm = f["PV"]
        j, k = [r for r in range(3) if r != i]
        perm[j], perm[k] = perm[k], perm[j]
        f["VP"] = (f["VP"][0], list(np.argsort(perm)))
        with pytest.raises(ValueError, match="closed route"):
            c.extend(l, f)
        assert (
            np.linalg.matrix_rank(TARGET[0, :, None] + TARGET[0] - TARGET, tol=1e-10)
            == 3
        )


def physical_pairs():
    J = charts.booked_generators()[:, :3, :3]
    J = J - J.conj()
    s = src.read()
    return {i + j: J[p] for i, j, p, *_ in s["arms"]} | {
        j + i: J[q] for i, j, _, q, *_ in s["arms"]
    }


def test_all_material_questions():
    rows = saved("compass_ranges")
    port = physical_pairs()
    phi = np.pi * np.arange(12)[:, None, None] / 6
    # Rodrigues formula on the three-dimensional service, without any
    # fitted frame directions, pulse programs or angle averaging.
    for via, tests in rows["routes"].items():
        for route, questions in tests.items():
            i, j = M.index(route[0]), M.index(route[-1])
            assert ("XT" not in route and "TX" not in route) or via == "X"
            assert ("YT" not in route and "TY" not in route) or via == "Y"
            for tag, counts in questions.items():
                total = np.zeros((3, 3), complex)
                R = np.eye(3)
                for x, y in pairwise(route):
                    here = x in "PXYHZ"
                    if tag == "T_side" or (tag == "switch_PW" and {x, y} == {"P", "W"}):
                        here = not here
                    J = port[x + y] if here or tag == "outgoing" else -port[y + x]
                    total += J
                    R = (
                        np.eye(3) + 1j * np.sin(phi) * J + (np.cos(phi) - 1) * (J @ J)
                    ) @ R
                exact = np.trace(R, axis1=1, axis2=2).real / 3
                assert (
                    abs(np.array(counts) / 2**43 - 1 - exact).max() < track.SIGN_ERROR
                )
                truth = np.linalg.norm(total) ** 2 / 2
                assert abs(track.square(counts) - truth) < track.DS
                if tag in track.RULES:
                    assert abs(truth - TARGET[i, j]) < 2e-13
    same(track.make(), saved("compass_report"))


def test_two_comparisons_force_a_consistent_side():
    port = physical_pairs()
    paths = ["WPVH", "WPVXT"]
    check = []
    for setting in product((0, 1), repeat=3):
        assignment = dict(zip(["PW", "VH", "XT"], setting, strict=True))
        result = []
        for path in paths:
            J = np.zeros((3, 3), complex)
            for i, j in pairwise(path):
                e = i + j if i + j in EDGES else j + i
                here = (i in "PXYHZ") != bool(assignment.get(e, 0))
                J += port[i + j] if here else -port[j + i]
            ref = TARGET[M.index(path[0]), M.index(path[-1])]
            result.append(abs(np.linalg.norm(J) ** 2 / 2 - ref) < 1e-12)
        assert all(result) == (len(set(setting)) == 1)
        check.append(result)
    assert np.array(check).sum(axis=0).tolist() == [4, 4]
    for survey in saved("compass_ranges")["routes"].values():
        for path in survey:
            assert sum(e in path or e[::-1] in path for e in ("PW", "VH", "XT")) <= 2


def test_clock_and_watched_histories():
    g, d = pi / 4, 1 / 216
    a = np.hypot(g, d)
    tau = a / atanh(d / a)
    prob = np.array([(g * np.sin(n * a) / a) ** 2 for n in (1, 2, 3)])
    x = prob[0]
    raw = saved("compass_signals")
    for t, team in raw["teams"].items():
        for e, counts in team["clocks"].items():
            assert abs(np.array(counts) / c.NC - prob).max() < c.TEP
            lo, hi = saved("compass_forecast")["surveys"][t]["clock"][e]["bounds"]
            assert lo < tau < hi
    for via, records in saved("compass_motion")["releases"].items():
        groups = records["matches"]
        for start in M:
            out = np.zeros(len(M))
            q = 1
            for layer in groups:
                for edge in layer:
                    if start in edge:
                        out[M.index(edge.replace(start, ""))] = q * x
                        q *= 1 - x
            out[M.index(start)] = q
            for team in raw["teams"].values():
                assert (
                    abs(np.array(team["visits"][via][start]) / 2**24 - out).max()
                    < 0.001
                )
        paths = {"P": 1}
        for n in range(6):
            nxt = {}
            for route, pr in paths.items():
                i = route[-1]
                targets = [e.replace(i, "") for e in groups[n % 5] if i in e]
                nxt[route + i] = pr * (1 - x if targets else 1)
                if targets:
                    nxt[route + targets[0]] = pr * x
            paths = nxt
        assert len(paths) == 11
        for home, field, count in records["paired"]:
            r = track.field_route(field)
            assert r == track.home_route(groups, home)
            assert abs(count / 2**34 - paths.pop(r)) < 5e-5
        assert not paths


def test_released_without_inspection():
    # Each colour location carries one unit of electric flux along the
    # unique path to H. Advance the two-by-two blocks and the inactive
    # phases explicitly, without importing the sector algorithm.
    for records in saved("compass_motion")["releases"].values():
        layers = records["matches"]
        edges = [e for group in layers for e in group]
        g = nx.Graph([tuple(e) for e in edges])
        assert nx.is_tree(g) and len(edges) == 8
        price = np.array([nx.shortest_path_length(g, l, "H") / 108 for l in M])
        u = np.eye(9)[0]
        for t, counts in enumerate(records["unmonitored"]):
            assert abs(np.array(counts) / 2**34 - abs(u) ** 2).max() < 5e-5
            v = np.exp(-1j * price) * u
            for edge in layers[t % 5]:
                i, j = map(M.index, edge)
                d = (price[i] - price[j]) / 2
                a = np.hypot(d, pi / 4)
                B = np.array([[d, -pi / 4], [-pi / 4, -d]])
                op = np.cos(a) * np.eye(2) - 1j * np.sin(a) * B / a
                v[[i, j]] = np.exp(-1j * (pi / 4 + (price[i] + price[j]) / 2)) * (
                    op @ u[[i, j]]
                )
            u = v
