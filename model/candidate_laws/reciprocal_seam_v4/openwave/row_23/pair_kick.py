"""Two lower waves, independent detunings and a held encounter on Level 4."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector
from . import cell_kick as c

OUT = Path(__file__).with_suffix(".json")
PATH = (2967, 2964, 2996, 2984, 3028, 3031, 3030, 2985, 2990, 2991, 2989, 2986)
EDGES = tuple(pairwise(PATH))


def guide(links, bias):
    order = sorted(EDGES, key=links.__getitem__)
    assert [links[e] for e in EDGES] == [19, 23, 22, 31, 30, 33, 32, 35, 34, 36, 19]
    fields = {e: (3 + bias) - 3 * ((j >= 4) + (j >= 10)) for j, e in enumerate(EDGES)}
    stock = {h: 5 if i in (4, 10) else 0 for i, h in enumerate(PATH)}
    s = Sector(order, stock, [fields[e] for e in order])
    assert [{order[k] for k in a} for a in s.layers] == [
        set(EDGES[::2]),
        set(EDGES[1::2]),
    ]
    g = nx.Graph(sorted(links))
    g.remove_edges_from(EDGES)
    demand = dict.fromkeys(g, 0) | dict.fromkeys(range(1, 7), 1)
    demand.update(zip(s.owners, s.exterior, strict=True))
    ext = {}
    for a, b in reversed(list(nx.bfs_edges(g, 0, sort_neighbors=sorted))):
        if demand[b]:
            ext[b, a] = demand[b]
            demand[a] += demand[b]
    assert demand[0] == 0
    pairs = []
    for word, flux in zip(s.words, s.fluxes, strict=True):
        x, y = sorted(PATH.index(h) for h, t in zip(s.owners, word, strict=True) if t)
        pairs.append((x, y))
        net = dict.fromkeys(g, 0)
        for (a, b), v in (ext | dict(zip(order, flux, strict=True))).items():
            assert links[a, b] == links[b, a] > 0
            net[a] += v
            net[b] -= v
        assert {h: t for h, t in net.items() if t} == dict.fromkeys(range(1, 7), 1) | {
            PATH[x]: -3,
            PATH[y]: -3,
        }
    return s, pairs, sorted([a, b, v] for (a, b), v in ext.items())


def sharp(s, pairs, rank):
    initial = np.eye(len(pairs))[pairs.index(((4, 10), (0, 4))[rank])]
    out = []
    for n, site in ((1, 4), (2, 5)):
        y = s.evolve(n, initial)
        i, j = [
            [
                pairs.index(tuple(sorted((t, k))))
                for k in (range(8, 12) if rank == 0 else range(3))
            ]
            for t in (site, site + 1)
        ]
        out.append(
            [np.linalg.norm(x) ** 2 for x in (y[i], y[j], (y[i] - y[j]) / np.sqrt(2))]
        )
    return out


def ports(a, b):
    return [abs(a) ** 2, abs(b) ** 2, abs(a - b) ** 2 / 2, abs(a + 1j * b) ** 2 / 2]


def wave(s, pairs, base, pitches):
    def half(k):
        return np.kron(
            np.exp(1j * (k + np.pi) * np.arange(-1, 2)), c.modes(base, k)[:, 0]
        ) / np.sqrt(3)

    a, b = map(half, pitches)
    x = np.array([a[i] * b[j - 6] if i < 6 <= j else 0j for i, j in pairs])
    reports = []
    for n in range(3):
        y = dict(zip(pairs, s.evolve(n, x), strict=True))
        reports.append([ports(y[2, 7], y[t]) for t in ((4, 7), (2, 9), (4, 9))])
    # Changed-law control. The only doubly occupied active link reachable
    # on this visit is (5,6), an invariant block of the B generator.
    return dict(
        pitches=pitches,
        reports=reports,
        contact=ports(y[4, 7], y[5, 6]),
        extra_contact=ports(y[4, 7], -1j * y[5, 6]),
    )


def fixed(s, pairs, k):
    # Left wave across three cells, right wave in the first cell on its side.
    ray = np.array([1, 1j]) / np.sqrt(2)
    a = np.kron(np.exp(1j * (np.pi + k) * np.arange(-1, 2)), ray) / np.sqrt(3)
    x = np.array([a[i] * ray[j - 6] if i < 6 and j in (6, 7) else 0j for i, j in pairs])
    y = dict(zip(pairs, s.evolve(2, x), strict=True))
    return ports(y[4, 7], y[5, 6])


def read():
    links = c.waves.wiring(False)
    base = c.guide(links, -1, [0] * 9)[:2]
    cases = []
    for bias in (0, 1):
        s, pairs, ext = guide(links, bias)
        cases.append(
            dict(
                bias=bias,
                exterior=ext,
                sharp=[sharp(s, pairs, j) for j in range(2)],
                fixed=[
                    [fixed(s, pairs, z * k) for z in (1, -1)]
                    for k in (1 / 6, 1 / 2, 1 / 3)
                ],
                launches=[
                    wave(s, pairs, base, k)
                    for k in ((1 / 6, -1 / 2), (1 / 2, -1 / 6), (1 / 2, -1 / 2))
                ],
            )
        )
    return dict(
        manifest_sha256=c.waves.step.PIN,
        source_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
        holders=PATH,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":"), allow_nan=False))
