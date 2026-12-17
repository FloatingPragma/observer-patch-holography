"""Two booked turns and one pass/fail record at home, Level 2.

Only the sampler knows the mouth numbers. A fresh launch chooses a
circular preparation, two pulse signs and one of the two final filters.
The sample retains every miss. The field and the histories of the moving
tags are separate comparisons.
"""

import argparse
import json
from functools import cache
from itertools import combinations, pairwise

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ... import charts
from . import registration

GUIDE = registration.GUIDE
ENDS = {152: 0, 153: 315}
SEEDS = {152: 16702152, 153: 16702153}
ANGLE = 2 * np.pi / 5
BASE = 8192
FINE = 2**20
SIGNS = [-1, 1]


def paths(graph, home):
    """Fixed routing independent of the active settings."""
    tree = nx.bfs_tree(graph, home, sort_neighbors=sorted)
    return nx.single_source_shortest_path(tree, home)


def transfer(graph, home):
    # A lower at 19 is balanced by the launched colour, 12 and 18.
    # Traversing another occupied site is allowed. Reverse the whole walk.
    routes = paths(graph, home)
    charge = {home: 1, 12: 1, 18: 1, 19: 5}
    field = {tuple(sorted(e)): 0 for e in graph.edges}
    for a in (home, 12, 18):
        for u, v in pairwise(nx.shortest_path(graph, a, 19)):
            field[min(u, v), max(u, v)] += 1 if u < v else -1
    for i in graph:
        assert (
            sum((1 if i < j else -1) * field[min(i, j), max(i, j)] for j in graph[i])
            == CHARGE_THIRDS[charge.get(i, 0)]
        )
    base = np.zeros(max(graph) + 1, dtype=int)
    for i, c in charge.items():
        base[i] = c
    for dest, path in routes.items():
        flux = field.copy()
        labels = base.copy()
        for c in (1, 2, 3):
            labels[home] = c
            for leg in (path, path[::-1]):
                assert labels[leg[0]] == c
                for u, v in pairwise(leg):
                    a, b = sorted((u, v))
                    z = swap_term(int(labels[a]), int(labels[b]), flux[a, b])
                    assert z.amplitude == 1
                    labels[a], labels[b], flux[a, b] = z.left, z.right, z.flux
                assert labels[leg[-1]] == c
            labels[home] = base[home]
            assert flux == field and np.array_equal(labels, base)
        assert path[-1] == dest
    return {i: len(path) - 1 for i, path in routes.items()}


@cache
def kernel(reverse=False):
    """Columns are negative hit, miss, positive hit including random settings."""
    p = charts.booked_generators()[:, :3, :3]
    opposite = charts._opposites()
    rot = np.array(
        [
            [
                (charts.pulse(opposite[m], -s * ANGLE) @ charts.pulse(m, s * ANGLE))[
                    :3, :3
                ]
                for m in range(12)
            ]
            for s in SIGNS
        ]
    )
    out = np.zeros((12, 12, 3))
    for a, s in enumerate(SIGNS):
        for b, t in enumerate(SIGNS):
            x, y = rot[a, :, None], rot[b, None, :]
            u = x @ y if reverse else y @ x
            state = u[:, :, None] @ p @ u[:, :, None].conj().swapaxes(-2, -1)
            for eta, detector in ((1, p), (-1, p[list(opposite)])):
                hits = np.einsum("abmij,mji->abm", state, detector).real
                assert hits.min() > -1e-12 and hits.max() < 1 + 1e-12
                prob = hits.mean(axis=-1) / 8
                out[:, :, 1 - s * t * eta] += prob
                out[:, :, 1] += 1 / 8 - prob
    np.testing.assert_allclose(out.sum(axis=-1), 1, rtol=0, atol=1e-13)
    return out


def shots(rng, p, n):
    return rng.multinomial(int(n), p).tolist()


def pair_distribution(bank, ports, h):
    """Two independent draws from signed contact ends. No position table."""
    w = np.zeros(12)
    z = np.linalg.norm(h, ord=1)
    for d, (p, q) in zip(h, ports, strict=True):
        w[p] += d / (2 * z)
        w[q] -= d / (2 * z)
    # Do not cancel ports of opposite sign when computing the hit rates.
    pos = np.zeros(12)
    neg = np.zeros(12)
    for d, (p, q) in zip(h, ports, strict=True):
        a, b = (p, q) if d >= 0 else (q, p)
        pos[a] += abs(d) / (2 * z)
        neg[b] += abs(d) / (2 * z)
    np.testing.assert_allclose(pos - neg, w, atol=1e-12)
    same = np.outer(pos, pos) + np.outer(neg, neg)
    diff = np.outer(pos, neg) + np.outer(neg, pos)
    return np.einsum("ab,abk->k", same, bank) + np.einsum(
        "ab,abk->k", diff, bank[:, :, ::-1]
    )


def held(graph, arcs, ports, bank, rng):
    # No spatial readings. Each h is defined by the two addresses, the
    # enrolment graph and the uniform path rule.
    links = [e for e in arcs if e[0] < e[1]]
    oriented = [(ports[a, b], ports[b, a]) for a, b in links]
    names = sorted(graph)
    b = nx.incidence_matrix(
        graph, nodelist=names, edgelist=links, oriented=True
    ).toarray()
    out = []
    for i, j in [*combinations(GUIDE, 2), (0, 3), (153, 155), (0, 16)]:
        y = np.zeros(len(names))
        y[names.index(i)], y[names.index(j)] = -1, 1
        v = np.linalg.solve((b @ b.T)[1:, 1:], y[1:])
        h = b[1:].T @ v
        np.testing.assert_allclose(b @ h, y, atol=1e-11)
        length = float(abs(h).sum())
        n = int(2**15 * round(length**4, 5) + 0.5)
        pr = pair_distribution(bank, oriented, h)
        out.append([i, j, round(length, 10), *shots(rng, pr, n)])
    return out


def generate(mounted=False):
    info, g, links, _ = registration.source(2, mounted)
    assert info["manifest_sha256"] == registration.MANIFEST[2]
    arcs = sorted((a, b) for a in g for b in g[a])
    ports = {pair: links[pair][0] for pair in arcs}
    guide = {tuple(sorted(e)) for e in pairwise(GUIDE)}
    assert guide.issubset({tuple(sorted(e)) for e in nx.bridges(g)})
    teams = {}
    for home, ref in ENDS.items():
        depth = transfer(g, home)
        rng = np.random.default_rng(SEEDS[home])
        tab = kernel(home == 153)
        pilots = [e for e in arcs if e[0] == ref]
        assert len(pilots) == 3
        data = []
        for e in arcs:
            n = FINE if tuple(sorted(e)) in guide else BASE
            data.append([shots(rng, tab[ports[p], ports[e]], n) for p in pilots])
        teams[home] = {
            "home": home,
            "seed": SEEDS[home],
            "references": pilots,
            "longest_one_way": max(depth.values()),
            "outcomes": data,
            "held": held(g, arcs, ports, tab, rng),
        }
    return {
        "source": info,
        "scope": "Synthetic independent two-turn launches. The trit is minus the product of the two pulse signs and the filter sign on a pass, zero on a miss. Reserved pairs include both endpoint signs. Columns are negative, zero, positive.",
        "arcs": arcs,
        "teams": teams,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", action="store_true")
    print(
        json.dumps(
            generate(ap.parse_args().mounted), separators=(",", ":"), allow_nan=False
        )
    )
