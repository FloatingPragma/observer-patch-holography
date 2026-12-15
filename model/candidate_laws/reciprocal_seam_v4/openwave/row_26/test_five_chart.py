"""Level 2 enrolled bridges, compensated five-colour chart and actual sweep."""

from itertools import pairwise, product
import json

import networkx as nx
import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ... import source
from ...cell import port_service
from ...dynamics import CHARGE_THIRDS, Sector

PATH = (152, 288, 291, 290, 153)
EDGES = tuple(pairwise(PATH))
PORTS = ((2, 1), (2, 0), (3, 10), (1, 2))
ARCHIVE = "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb"


def chart():
    index = source.RUNS / "manifest.json"
    assert (
        source.digest(index)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    data = json.loads(index.read_bytes())
    assert data["release"] == "20261203-electric-seams-v1"
    row = next(q for q in data["runs"] if q["level"] == 2 and q["seed"] == 2026120113)
    file = source.RUNS / row["archive"]
    assert source.digest(file) == row["archive_sha256"] == ARCHIVE
    with np.load(file, allow_pickle=False) as z:
        assert int(z["level"]) == 2 and int(z["seed"]) == 2026120113
        peer, back, mouths, raw = [
            z[k] for k in ("neighbors", "reverse", "mouths", "primary_rows")
        ]
        reports = z["first_receipts"]
    slots, _ = source.native_inputs(peer, back, raw)
    depth = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, j): k for i, ports in enumerate(slots) for k, j in ports}
    for (i, j), k in links.items():
        h = links[j, i]
        assert peer[i, k] == j and back[i, k] == h
        assert depth[i, k] == depth[j, h] > 0
        assert (int(raw[i, 7]) >> k) & (int(raw[j, 7]) >> h) & 1
    g = nx.Graph(links.keys())
    assert all(nx.has_path(g, 0, i) for i in PATH)
    bridges = nx.Graph(nx.bridges(g))
    assert nx.node_connected_component(bridges, 152) == set(PATH)
    assert all(bridges.has_edge(a, b) for a, b in EDGES)
    assert all((reports[i, j] >> 4) == 1 for e in EDGES for i, j in (e, e[::-1]))
    ports = tuple(
        (int(mouths[i, links[i, j]]), int(mouths[j, links[j, i]])) for i, j in EDGES
    )
    assert ports == PORTS
    priority = [int(depth[i, links[i, j]]) for i, j in EDGES]
    assert priority == [25, 24, 23, 4]
    return g, ports, priority


def test_compensators():
    g, _, _ = chart()
    assert tuple(CHARGE_THIRDS[:6]) == (0, 1, 1, 1, 0, -3)

    def check(field, positive, negative):
        assert all(g.has_edge(a, b) for a, b in field)
        assert [field[e] for e in EDGES] == [1, 2, 3, 4]
        assert all(field[j, i] == -v for (i, j), v in field.items())
        stock = dict.fromkeys(g, 0)
        stock.update(dict.fromkeys((*PATH, *positive), 1))
        stock.update(dict.fromkeys(negative, 5))
        for i in g:
            assert sum(field[i, j] for j in g[i]) == CHARGE_THIRDS[stock[i]]
        return sum(field[i, j] ** 2 for i, j in g.edges)

    sharp = {
        **dict(zip(EDGES, range(1, 5), strict=True)),
        (153, 155): 3,
        (153, 158): 2,
        (159, 158): 1,
    }
    short = {
        (i, j): sharp.get((i, j), 0) - sharp.get((j, i), 0) for i in g for j in g[i]
    }
    assert check(short, [159], [155, 158]) == 44
    cycle = (153, 155, 154, 157, 159, 158, 153)
    assert sum(short[e] for e in pairwise(cycle)) == 2
    phi = {
        146: -1,
        152: 14,
        153: 4,
        155: 2,
        157: -1,
        158: 1,
        288: 13,
        290: 8,
        291: 11,
        302: 1,
        309: -1,
    }
    gradient = {(i, j): phi.get(i, 0) - phi.get(j, 0) for i in g for j in g[i]}
    assert (
        check(gradient, [149, 302, 311, 317], [146, 157, 309])
        == sum(phi.get(i, 0) for i in (*PATH, 149, 302, 311, 317)) + 9
    )
    assert sum(gradient[e] for e in pairwise(cycle)) == 0


def test_registered_origin_and_shifted_cut():
    _, _, priority = chart()
    order = sorted(range(4), key=priority.__getitem__)
    assert order == [3, 2, 1, 0]
    grid = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243)
    turns = [
        (eye + 1j * eye[grid.swapaxes(i, i + 1).ravel()]) / (1 + 1j) for i in range(4)
    ]
    a, b = turns[3] @ turns[1], turns[2] @ turns[0]
    phase = np.exp(-1j * 30 / 108)
    raw = np.zeros((3, 243, 243), complex)
    visited = set()
    for col, word in enumerate(product((1, 2, 3), repeat=5)):
        if col in visited:
            continue
        sector = Sector(
            [EDGES[i] for i in order],
            dict(zip(PATH, word, strict=True)),
            [i + 1 for i in order],
        )
        assert sector.layers == ((0,), (1,), (2,), (3,))
        assert dict(zip(sector.owners, sector.exterior, strict=True)) == {
            i: 5 * int(i == 153) for i in PATH
        }
        assert all(f == (4, 3, 2, 1) for f in sector.fluxes)
        sites = [sector.owners.index(i) for i in PATH]
        ids = [grid[tuple(w[k] - 1 for k in sites)] for w in sector.words]
        for j, index in enumerate(ids):
            v = np.eye(len(ids))[j]
            for t, n in enumerate((2, 4, 6)):
                raw[t, ids, index] = sector.evolve(n, v)
        visited.update(ids)
    assert len(visited) == 243
    prefix, plain, six = raw
    close(prefix, phase**2 * turns[2] @ turns[3])
    close(prefix @ prefix.conj().T, eye)
    # A supplied inverse image reaches the cut at record two.
    close(six @ prefix.conj().T, phase**4 * b @ a)
    close(plain, phase**4 * turns[0] @ turns[1] @ turns[2] @ turns[3])
    assert np.linalg.norm(plain - phase**4 * b @ a) > 1


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def test_signed_axes_from_both_ports():
    _, pairs, _ = chart()
    p = np.asarray(port_service())[:, :3, :3]
    close(p @ p, p)
    score = np.einsum("ijk,lkj->il", p, p - p.conj()).real
    # Independent slow band of the twelve-port cell.
    laplace = 5 * np.eye(12)
    for i, j in CELL_SEAMS:
        laplace[i, j] = laplace[j, i] = -1
    _, axes = np.linalg.eigh(laplace)
    close(score, 4 * axes[:, 1:4] @ axes[:, 1:4].T)
    delta = np.array([(np.eye(12)[i] - np.eye(12)[j]) / 2 for i, j in pairs])
    gram = delta @ score @ delta.T
    c = 1 / np.sqrt(5)
    a = (1 + c) / 2
    close(gram[:3, :3], [[1, a, 0], [a, a, a / 2], [0, a / 2, a]])
    close(gram[3], -gram[0])
    close(np.linalg.det(gram[:3, :3]), (1 - c) / 40)
    assert np.linalg.matrix_rank(gram, tol=1e-11) == 3
    area = (gram.diagonal()[:-1] * gram.diagonal()[1:] - gram.diagonal(1) ** 2) / 4
    close(area, [1 / 20, 3 * a * a / 16, a / 4])
    # Dropping the imaginary parts of the preparations erases every contrast.
    close(np.einsum("ijk,lkj->il", p.real, p - p.conj()), 0)
