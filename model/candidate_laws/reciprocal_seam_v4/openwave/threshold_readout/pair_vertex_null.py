"""Same exchange graph with fixed electric writes, and two single-lower controls."""

from hashlib import sha256
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import pair_vertex_return as r

p = r.p
G = p.m.GUIDE


def controls(mounted=False):
    s, ids, _, meta = p.setup(mounted)
    _, graph = p.m.wiring(mounted)
    labels = dict.fromkeys(G, 1)
    labels[14], labels[32] = 2, 3
    pure = p.m.Sector(s.edges, labels, [0] * 11)
    assert pure.exterior == (1,) * 12 and not np.any(pure.electric)
    assert np.array_equal(s.swaps, pure.swaps)
    stock = {i: -3 for i in range(4)}
    assert not set(stock).intersection(G)
    need = {i: stock.get(i, int(i in G)) for i in graph}
    fixed = []
    for a, b in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if need[b]:
            fixed.append([b, a, need[b]])
            need[a] += need[b]
            need[b] = 0
    assert not any(need.values())
    x = pure.evolve(1, np.eye(132)[ids[2, 3]])
    local = [abs(x[ids[3, 2]]) ** 2]
    for f, extra in ((1, (58, 76)), (2, (17, 14))):
        assert graph.has_edge(*extra) and extra[0] not in G
        labels = dict.fromkeys(G, 0)
        labels[35] = 5
        lower = p.m.Sector(
            s.edges, labels, [f - 3 * int(G.index(a) >= 2) for a, _ in s.edges]
        )
        assert lower.exterior == tuple(
            -f * int(i == 14) - (3 - f) * int(i == 76) for i in lower.owners
        )
        x = lower.evolve(1)
        j = next(k for k, w in enumerate(lower.words) if w[lower.owners.index(34)] == 5)
        assert abs(abs(x[0]) ** 2 + abs(x[j]) ** 2 - 1) < 1e-12
        local.extend((abs(x[j]) ** 2, abs(x[0] - x[j]) ** 2 / 2))
    return pure, fixed, p.record(local), meta


def read(mounted=False):
    raw = Path(r.__file__).with_suffix(".json").read_bytes()
    pure, fixed, local, meta = controls(mounted)
    _, _, ix, ports = r.basis()
    u = np.eye(132)
    for layer in pure.layers:
        u = expm(-1j * pure._generator(layer)) @ u
    u = u[np.ix_(ix, ix)]
    # Mean complex one-sweep return on sharp sorted inputs via two bypass ports.
    trace = []
    for matrix in (u, r.sweep()[2]):
        t = np.trace(matrix[:66, :66]) / 66
        trace.append([(1 + t.real) / 2, (1 + t.imag) / 2])
    return dict(
        return_sha256=sha256(raw).hexdigest(),
        manifest_sha256=meta["manifest_sha256"],
        unit=r.UNIT,
        fixed=fixed,
        local=local,
        quadratures=p.record(trace),
        pure=[r.wave_train(u, ports, w) for w in r.FREQ],
    )


verify = p.replay("local", "quadratures", "pure")

if __name__ == "__main__":
    p.cli(read, __file__, verify=verify)
