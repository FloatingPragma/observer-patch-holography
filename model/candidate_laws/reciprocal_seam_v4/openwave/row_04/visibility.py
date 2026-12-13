"""From the occupied port calibration and one empty-link check to a tree of markers."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import cell
from ...dynamics import Sector, PHASE_DENOMINATOR
from ...research.free_records.box import cli
from ..onset import gauge_route
from ..row_02.apparatus import wiring

TAIL = gauge_route.TAIL
ROUTE = (0, 4, 7, 6)
AGES = (0, 1, 19, 37, 256, 1024)


def guide(links):
    graph = nx.Graph(sorted(links))
    graph.remove_nodes_from(TAIL[1:])
    assert nx.is_connected(graph)
    return list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))


def release(links, edges, marker=2):
    edges = sorted(edges, key=links.__getitem__)
    sites = sorted(set(sum(edges, ())))
    assert not set(sites).intersection(TAIL[1:])
    labels, hold = cell.reference(2)
    assert all(links[e] == links[e[::-1]] for e in edges)
    s = Sector(edges, {i: marker if i == 0 else 0 for i in sites}, [0] * len(edges))
    positions = [s.owners[w.index(marker)] for w in s.words]
    for pos, fields in zip(positions, s.fluxes, strict=True):
        actual = dict.fromkeys(range(80), 0)
        for (a, b), q in zip(edges, fields, strict=True):
            assert q in (0, -1)
            actual[a] += q
            actual[b] -= q
        for a, b, q in zip(TAIL[:-1], TAIL[1:], hold, strict=True):
            assert links[a, b] == links[b, a] > 0
            actual[a] += q
            actual[b] -= q
        expected = dict.fromkeys(range(80), 0)
        expected[pos] = 1
        for a, i in zip(TAIL[1:], labels, strict=True):
            expected[a] = cell.Q[i - 1]
        assert actual == expected
    return s, positions


def bridge(links):
    s, sites = release(links, list(zip(ROUTE, ROUTE[1:])))
    assert s.layers[0] == (s.edges.index((4, 7)),)
    col = Sector(((0, 16),), {0: 2, 16: 0}, (0,)).evolve(1)
    a = col[0]
    weight = float(abs(a) ** 2)
    chi = 1 / PHASE_DENOMINATOR
    v = np.zeros(4, complex)
    probe = v.copy()
    idx = [sites.index(i) for i in (0, 4, 6)]
    v[idx] = 1 / sqrt(3)
    probe[idx] = np.array([1, a * np.exp(-1j * chi), np.exp(-3j * chi)]) / sqrt(
        2 + weight
    )
    out = s.evolve(1, v)
    prob = float(abs(np.vdot(probe, out)) ** 2)
    assert abs(prob - (2 + weight) / 3) < 1e-13
    words = (probe.conj() * out)[idx]
    # An unread device copies the active-pair occupancy only. A second
    # control copies the electric value if the active link is empty.
    occupancy = float(abs(words[0] + words[2]) ** 2 + abs(words[1]) ** 2)
    separated = float(sum(abs(words) ** 2))
    return dict(
        stay=weight,
        ceiling=(2 + weight) / 3,
        pass_rate=prob,
        copy_occupancy=occupancy,
        copy_both=separated,
        visibility_error_multiplier=sqrt(3 * (2 + weight) / weight),
    )


def analyzer(v, addresses):
    a, b = v[addresses.T]
    # Every row contains a plus and minus reading for both phase settings.
    # The remaining probability records a position outside this matching.
    return np.column_stack([abs(a + z * b) ** 2 / 2 for z in (1, -1, 1j, -1j)])


def assess(events):
    rates = np.array(events)
    pairs = rates[:, ::2] + rates[:, 1::2]
    np.testing.assert_allclose(pairs[:, 0], pairs[:, 1], atol=1e-12, rtol=0)
    assert min(rates.ravel()) >= 0 and max(pairs.sum(axis=0)) <= 1 + 1e-11
    delta = (rates[:, ::2] - rates[:, 1::2]) / 2
    return (
        float(pairs[:, 0].sum()),
        float(np.linalg.norm(delta, axis=1).sum()),
        np.abs(delta).sum(axis=0).tolist(),
    )


def frames(s, sites):
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    frame = []
    u = np.eye(len(sites), dtype=complex)
    for layer, gate in zip(s.layers, gates, strict=True):
        ids = np.array([[sites.index(a) for a in s.edges[j]] for j in layer])
        frame.append((ids, gate))
        u = gate @ u
    return frame, u


def window(s, sites, age):
    frame, u = frames(s, sites)
    v = np.linalg.matrix_power(u, age // len(frame)) @ s.launch()
    for j in range(age % len(frame)):
        v = frame[j][1] @ v
    sample = []
    for j in range(age, age + len(frame)):
        ids, gate = frame[j % len(frame)]
        a = analyzer(v, ids)
        v = gate @ v
        b = analyzer(v, ids)
        sample.append([a.tolist(), b.tolist()])
    values = [assess(r) for pair in sample for r in pair]
    return dict(
        start=age,
        readings=sample,
        coverage=sum(t[0] for t in values[::2]),
        sum_contrast=sum(t[1] for t in values),
        strongest_tv=max(max(t[2]) for t in values),
    )


def read(mounted=False):
    info, links = wiring(mounted)
    raw = Path(gauge_route.__file__).with_suffix(".json").read_bytes()
    gauge = json.loads(raw)
    assert info["manifest_sha256"] == gauge["manifest"]
    check = bridge(links)
    t = gauge["registered"]["B1"]["sharp"][1]
    assert abs(t + check["stay"] - 1) < 1e-14
    s, sites = release(links, guide(links))
    assert len(sites) == 76
    z = sqrt(t * (1 - t))
    rows = [window(s, sites, n) for n in AGES]
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        port_sha256=sha256(raw).hexdigest(),
        transfer=t,
        bridge=check,
        edges=[list(e) for e in s.edges],
        layers=[list(layer) for layer in s.layers],
        contrast_floor=z,
        tv_floor=z / (4 * len(s.layers)),
        trials=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
