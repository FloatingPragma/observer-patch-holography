"""Compare stationary matter frequencies, impulse and a blind face reader on true bridges."""

import json
from itertools import pairwise

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ..consensus import recoil
from ..joint_field.first import source
from . import step

SITES = (288, 291, 290, 481, 483, 480)
SIGNS = np.array([1, -1, -1, 1, 1, -1])
PITCH = (0.0, 0.1, -0.1, 0.4, -0.4)


def setup(mounted=False):
    step.wire(mounted)
    c = source.sphere_chart(
        f"level4-seed{source.SEED}", "registered", *source.archive(4)
    )
    graph = nx.Graph(c.seams)
    cuts = {tuple(sorted(e)) for e in nx.bridges(graph)}
    assert cuts == {e for i, e in enumerate(c.seams) if c.bridge(i)}
    assert len(cuts) == 263
    # Search the complete component. Select a longest alternating bridge path.
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as a:
        ranks = np.ascontiguousarray(a["primary_rows"][:, 8:14]).view("<u2")
        priority = {
            (i, int(j)): int(ranks[i, u])
            for i, row in enumerate(a["neighbors"])
            for u, j in enumerate(row)
        }
    paths = []
    for _, row in nx.all_pairs_shortest_path(nx.Graph(sorted(cuts))):
        for path in row.values():
            p = np.array([priority[x] for x in pairwise(path)])
            if len(path) >= 6 and np.all(np.diff(p)[1:] * np.diff(p)[:-1] < 0):
                paths.append(tuple(path))
    assert len(paths) == 4 and min(paths) == SITES and max(map(len, paths)) == 6
    assert sorted(p for p in paths if p[0] < p[-1]) == [SITES, SITES[:-1] + (482,)]
    edges = list(pairwise(SITES))
    order = sorted(edges, key=priority.__getitem__)
    s = Sector(order, {a: 4 if a == 288 else 0 for a in SITES}, [0] * 5)
    ix = [
        next(i for i, w in enumerate(s.words) if w[s.owners.index(v)] == 4)
        for v in SITES
    ]
    assert np.count_nonzero(s.fluxes) == 0
    layers = [sorted(edges.index(order[k]) for k in layer) for layer in s.layers]
    assert layers == [[1, 3], [0, 2, 4]]
    indices = [c.index[tuple(sorted(e))] for e in edges]
    assert all(not any(f.get(i, 0) for f in c.curl) for i in indices)
    dist = nx.multi_source_dijkstra_path_length(graph, SITES)
    live = min(
        (min(dist[a], dist[b]), i)
        for i, (a, b) in enumerate(c.seams)
        if not c.bridge(i)
    )[1]
    return c, s, ix, layers, [priority[e] for e in edges], indices, live


def read(mounted=False):
    c, s, ix, layers, ranks, ids, live = setup(mounted)

    def push(n, x):
        z = np.zeros(6, complex)
        z[ix] = x
        return s.evolve(n, z)[ix]

    u = np.ones(6) / np.sqrt(6)
    v = SIGNS * u
    stationary = []
    for x in [u, v]:
        z = np.zeros(6, complex)
        z[ix] = x
        stationary.append(
            [
                [
                    (1 - a) / 2
                    for a in s.work(s.evolve(t, z), s.layers[t % 2])["swap_means"]
                ]
                for t in range(2)
            ]
        )
    phase = [
        [float(abs(push(t, (u + z * v) / np.sqrt(2))[0]) ** 2) for z in (1, 1j)]
        for t in range(9)
    ]
    impulses = []
    for pitch in PITCH:
        start = u * np.exp(1j * pitch * np.arange(6))
        out = abs(push(1, start)) ** 2
        impulses.append(
            dict(
                pitch=pitch,
                occupancy=out.tolist(),
                shift=float((out - 1 / 6) @ np.arange(6)),
            )
        )
    k, _, modes = recoil.modes(ranks)
    frequencies, reports = recoil.measure(modes, layers)
    for n, col in enumerate(modes.T):
        np.testing.assert_allclose(
            push(2, col), np.exp(-1j * frequencies[n]) * col, atol=1e-12, rtol=0
        )
    m, c2 = recoil.infer(k[0], frequencies[0], k[1], frequencies[1])
    control = sum(
        float(c.curl[f][live]) ** 2 / float(c.areas[f]) for f, _ in c.sides[live]
    )
    return dict(
        release=step.s.RELEASE,
        level=4,
        seed=source.SEED,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        path=SITES,
        links=ids,
        ranks=ranks,
        layers=layers,
        control=c.seams[live],
        unit_write_first_change=-control / 9,
        odd_rates=[
            [[round(x, 14) + 0.0 for x in row] for row in cols] for cols in stationary
        ],
        receiver_288=phase,
        impulses=impulses,
        wavenumbers=k.tolist(),
        frequency_readings=frequencies.tolist(),
        quadratures=np.array(reports).tolist(),
        inferred_gap=m,
        inferred_speed_squared=c2,
        third_forecast=np.sqrt(m * m + c2 * k[2] ** 2) - m,
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(read("--mounted" in sys.argv), indent=2))
