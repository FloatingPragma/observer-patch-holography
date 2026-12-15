"""From two local detunings to an uninterrupted transfer across zero group speed."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
PATH = waves.PATH
EDGES = list(pairwise(PATH))
SOURCE = Path(waves.__file__).with_suffix(".json")


def guide(links, f, ramp):
    base, ix, ext = waves.short.alternating(links, f, PATH)
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(EDGES)
    exterior = {(a, b): v for a, b, v in ext}
    for edge, delta in zip(EDGES, ramp, strict=True):
        if delta:
            for a, b in pairwise(nx.shortest_path(graph, edge[1], edge[0])):
                if (b, a) in exterior:
                    exterior[b, a] -= delta
                else:
                    exterior[a, b] = exterior.get((a, b), 0) + delta
    fields = [
        v + ramp[EDGES.index(e)]
        for e, v in zip(base.edges, base.fluxes[0], strict=True)
    ]
    s = Sector(base.edges, dict(zip(base.owners, base.initial, strict=True)), fields)
    assert s.words == base.words
    for i, j in enumerate(ix):
        balance = dict.fromkeys(graph, 0)
        for (a, b), v in (
            exterior | dict(zip(s.edges, s.fluxes[j], strict=True))
        ).items():
            balance[a] += v
            balance[b] -= v
        assert {a: v for a, v in balance.items() if v} == {
            1: 1,
            2: 1,
            3: 1,
            PATH[i]: -3,
        }
    return (
        s,
        ix,
        sorted([int(a), int(b), int(v)] for (a, b), v in exterior.items() if v),
    )


def release(s, ix, x, n):
    raw = np.zeros(10, complex)
    raw[ix] = x
    return s.evolve(n, raw)[ix]


def launch(k, r):
    return np.kron(np.exp(1j * (np.pi + k) * np.arange(-2, 3)), r) / np.sqrt(5)


def modes(base, k):
    s, ix = base
    z = np.stack(
        [release(s, ix, launch(k, r), 2)[4:6] for r in np.eye(2)], axis=1
    ) * np.sqrt(5)
    z /= np.sqrt(np.linalg.det(z))
    if np.trace(z).real < 0:
        z = -z
    eigen, rays = np.linalg.eig(z)
    return rays[:, np.argsort(eigen.imag)]


def calibrate(s, ix):
    answer = []
    for n, j in [(1, 4), (2, 5)]:
        a, b = release(s, ix, np.eye(10)[4], n)[j : j + 2]
        answer.append([abs(a) ** 2, abs(b) ** 2, abs(a - b) ** 2 / 2])
    return answer


def increments(sharp, g):
    (_, p, u), (_, r, w) = sharp
    return g * (1 - 2 * u) / p, g * (p - 2 * w) / r


def fringe(x):
    a, b = x[4:6], x[6:8]
    return [np.linalg.norm(a - b) ** 2 / 2, np.linalg.norm(a + 1j * b) ** 2 / 2]


def trial(base, live, k, out):
    x = launch(k, modes(base, k)[:, 0])
    plus, minus = modes(base, out).T
    stops = [release(*live, x, n) for n in range(3)]

    def current(src, state):
        return [abs(release(*src, state, n)[4]) ** 2 for n in (1, 2)]

    at = stops[-1][4:6]
    # The same phase-preserving two-outcome analyser in each cell, no address tag.
    transmitting = np.outer(stops[-1].reshape(5, 2) @ plus.conj(), plus).ravel()
    norm = np.linalg.norm(transmitting)
    transmitted = [v * norm**2 for v in current(base, transmitting / norm)]
    return dict(
        k=k,
        analyser=out,
        fringes=[fringe(y) for y in stops],
        source=current(base, x),
        target=current(base, launch(out, plus)),
        driven=[abs(y[4]) ** 2 for y in stops[1:]],
        transmitted=transmitted,
        orders=[abs(np.vdot(r, at)) ** 2 for r in (plus, minus)],
    )


def read():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    links = waves.wiring(False)
    assert data["manifest_sha256"] == waves.step.PIN
    arms = []
    for f in (-1, 0):
        base, ix, ext = guide(links, f, [0] * 9)
        assert ext == data["charged"][f + 1]["external"]
        for m in (1, 2, -1):
            step = m / 18
            for placement in ("odd", "even"):
                ramp = [m if i % 2 == int(placement == "odd") else 0 for i in range(9)]
                s, jx, outside = guide(links, f, ramp)
                arms.append(
                    dict(
                        f=f,
                        units=m,
                        placement=placement,
                        exterior=outside,
                        sharp=calibrate(s, jx),
                        flights=[
                            trial((base, ix), (s, jx), r * step, (r - 2) * step)
                            for r in (1, 3)
                        ],
                    )
                )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        manifest_sha256=data["manifest_sha256"],
        holders=list(PATH),
        neutral=data["neutral"]["transfer"],
        arms=arms,
    )


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":"), allow_nan=False))
