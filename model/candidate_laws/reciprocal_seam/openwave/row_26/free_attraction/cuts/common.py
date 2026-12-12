"""Three two-gateway histories and the chart with all three gateways offered."""

from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import eigh

from ....row_29.forced_step.forced_step import archive, sphere_chart, SEED

HERE = Path(__file__).resolve().parent
X = 59
LEAVES = (57, 58, 56)


def inputs():
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    data = json.loads(manifest)
    assert data["release"] == "20261203-electric-seams-v1"
    item = next(r for r in data["runs"] if r["level"] == 1 and r["seed"] == SEED)
    return dict(
        release=data["release"],
        manifest_sha256=sha256(manifest).hexdigest(),
        sphere_sha256=item["archive_sha256"],
        seed=SEED,
    )


class Wiring:
    def __init__(self):
        self.g, self.r, self.m = archive(1)
        assert tuple(self.g[X]) == LEAVES and list(self.m[X]) == [True, True, False]
        self.base = self.chart()
        self.graph = nx.Graph(self.base.seams)
        self.core = [self.index(X, y) for y in LEAVES]
        self.dist = nx.single_source_shortest_path_length(self.graph, X)
        self.faces = {f for i in self.core for f, s in self.base.sides[i]}
        assert self.faces == {21, 25, 27}
        self.C = self.matrix(self.base)
        self.A = np.array(self.base.areas, float)
        self.L = self.C.T @ self.C
        self.D = np.zeros((len(self.g), len(self.base.seams)), int)
        for i, (a, b) in enumerate(self.base.seams):
            self.D[a, i] = 1
            self.D[b, i] = -1
        assert not (self.D @ self.C).any()
        self.remotes = [
            i
            for i, e in enumerate(self.base.seams)
            if min(self.dist[a] for a in e) >= 3
            and self.faces.isdisjoint(f for f, s in self.base.sides[i])
            and not self.base.bridge(i)
        ]

    def index(self, a, b):
        return self.base.index[min(a, b), max(a, b)]

    def matrix(self, chart):
        c = np.zeros((len(self.base.seams), chart.faces), int)
        for j, face in enumerate(chart.curl):
            for i, s in face.items():
                c[self.index(*chart.seams[i]), j] = s
        return c

    def chart(self, *cuts):
        g, r, m = self.g, self.r, self.m.copy()
        m[X, :] = m[g[X], r[X]] = True
        for i in cuts:
            a, b = self.base.seams[i]
            m[a, g[a] == b] = False
            m[b, g[b] == a] = False
        q = sphere_chart("Level 1", "static enrollment", g, r, m)
        assert (
            len(q.owners) == 80
            and len(q.seams) == 106 - len(cuts)
            and q.faces == 28 - len(cuts)
        )
        return q

    def detector(self, cuts):
        q = self.chart(*cuts)
        c = self.matrix(q)
        a = np.array(q.areas, float)
        assert not (self.D @ c).any() and abs(a.sum() - self.A.sum()) < 1e-10
        M = (c.T @ c) / np.sqrt(a[:, None] * a[None, :])
        w, V = eigh(M)
        assert abs(w[0]) < 1e-10 < w[1] and w[-1] < 9 + 1e-10
        return c, a, w[1:], V[:, 1:] / np.sqrt(a[:, None])
