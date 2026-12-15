"""Phase-cycled charged launches and local hits with the other charge unobserved."""

from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import price_distance as pd

OUT = Path(__file__).with_suffix(".json")
ANCHORS = (0, 11)
LAUNCHES = (2, 4, 6)


def records(s, words):
    # Initial sharp words have distinct compensating writes inside this sector.
    v = np.array(
        [
            ((words[:, a] == 5) & (words[:, j] != 0)).astype(float)
            for a in ANCHORS
            for j in LAUNCHES
        ]
    ).T
    assert np.all(v.sum(axis=0) == 1)
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    frames = [v]
    for n in range(5):
        frames.append(gates[n % 2] @ frames[-1])
    hits = []
    for n in range(2, 6):
        # Every stop uses new copies. Only a local test of colour 1.
        mask = words[:, 2 + n] == 1
        ports = frames[n][mask].reshape(-1, 2, 3)
        a, b = ports[:, :, :1], ports[:, :, 1:]
        rates = np.stack(
            [np.sum(abs(a + z * b) ** 2, axis=0) / 2 for z in (1, -1, 1j, -1j)], axis=-1
        )
        sharp = np.stack(
            [np.sum(abs(f[mask]) ** 2, axis=0).reshape(2, 3) for f in frames[: n + 1]]
        )
        hits.append(
            dict(n=n, sharp=sharp.round(13).tolist(), fringe=rates.round(13).tolist())
        )
    return hits


def extract(rates):
    plus, minus, ip, im = np.moveaxis(np.array(rates), -1, 0)
    return ((plus - minus) + 1j * (im - ip)) / 2


def step(left, right):
    return np.angle(extract(right) * extract(left).conj())


def read():
    links = pd.k.c.waves.wiring(False)
    s, words, _ = pd.guide(links, 1)
    nominal = records(s, words)
    # Close a minus-one shift of all guide fluxes by an exterior path.
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(pd.k.EDGES)
    path = nx.shortest_path(graph, pd.k.PATH[0], pd.k.PATH[-1])
    shifted = Sector(
        s.edges, dict(zip(s.owners, s.initial, strict=True)), np.array(s.fluxes[0]) - 1
    )
    assert shifted.words == s.words
    assert np.all(np.array(shifted.fluxes) == np.array(s.fluxes) - 1)
    control, wc, _ = pd.guide(links, 2)
    null = records(control, wc)
    s.electric *= 0
    return dict(
        manifest_sha256=pd.k.c.waves.step.PIN,
        preparation_sha256=sha256(pd.OUT.read_bytes()).hexdigest(),
        holders=list(pd.k.PATH),
        bias_return=path,
        nominal=nominal,
        shifted=records(shifted, words),
        electric_off=records(s, words),
        tag2_max=max(np.max(row[key]) for row in null for key in ("sharp", "fringe")),
    )


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":"), allow_nan=False))
