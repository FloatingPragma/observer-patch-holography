"""Find the first registered three-gateway instruments by graph distance and owner."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..charged_tags.columns import LAW, digest
from ..signed_current.archive import MANIFEST, RELEASE, RUN
from ...row_13.released_field.frozen_aperture import Aperture

HERE = Path(__file__).resolve().parent
ANCHOR = 1569405423
MANIFESTS = [
    "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
]
ARRAYS = [
    "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
    "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb",
    "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130",
    "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593",
]


class Wiring:
    def __init__(self, level, archive=None):
        self.level = level
        if level == 202:
            assert archive and digest(archive/RUN/"manifest.json") == MANIFEST
            a = Aperture(archive/RUN)
            self.ids, self.rows, self.elec, self.nbr, self.back = a.ids, a.rows, a.electric, a.nbr, a.back
            self.core = a.enclosed
            self.origin, self.manifest = ANCHOR, MANIFEST
        else:
            file = LAW/"runs"/f"level{level}-seed2026120113.npz"
            self.manifest = MANIFESTS[level-1]
            assert digest(file) == ARRAYS[level-1]
            if archive:
                mount = archive/f"level{level}"
                assert digest(mount/"manifest.json") == self.manifest
                assert digest(mount/file.name) == digest(file)
            with np.load(file, allow_pickle=False) as d:
                self.rows, self.elec, self.nbr, self.back = [
                    d[k] for k in ["primary_rows", "electric", "neighbors", "reverse"]]
            self.ids = np.arange(len(self.rows), dtype=np.uint64)
            self.core = np.ones(len(self.rows), dtype=np.uint8)
            self.origin = 0

    @lru_cache(maxsize=None)
    def index(self, u):
        i = int(self.ids.searchsorted(np.uint64(u)))
        assert int(self.ids[i]) == u and self.core[i]
        return i

    @lru_cache(maxsize=None)
    def read(self, u):
        i = self.index(u)
        out = {}
        for s in range(3):
            if not int(self.rows[i,7]) & (1 << s):
                continue
            j = int(self.nbr[i,s])
            t = int(self.back[i,s])
            assert 0 <= j < len(self.ids) and self.core[j] and t < 3
            if not int(self.rows[j,7]) & (1 << t):
                continue
            assert int(self.nbr[j,t]) == i and int(self.back[j,t]) == s
            def rank(z, a):
                return int.from_bytes(self.rows[z, 8+2*a:10+2*a].tobytes(), "little")
            r = rank(i, s)
            assert r > 0 and r == rank(j, t)
            assert int(self.elec[i,s]) == -int(self.elec[j,t])
            out[s] = (int(self.ids[j]), t, r, int(self.elec[i,s]), int(self.rows[i,4+s]))
        return out

    def hexagon(self, u, s):
        a, t = u, s
        ring = []
        for _ in range(6):
            if t not in self.read(a) or a in ring:
                return None
            ring.append(a)
            a, b, *_ = self.read(a)[t]
            t = (b+1) % 3
        return ring if (a, t) == (u, s) else None

    def star(self, o):
        wires = self.read(o)
        if len(wires) != 3:
            return "fewer_than_three"
        rings = [self.hexagon(o, s) for s in range(3)]
        if not all(rings):
            return "missing_hexagon"
        spokes = sorted(wires, key=lambda s:(wires[s][2], s))
        leaves = [wires[s][0] for s in spokes]
        ranks = [wires[s][2] for s in spokes]
        if len(set(ranks)) < 3:
            return "ambiguous_order"
        stars, tips = [], []
        for k, a in enumerate(leaves):
            b = leaves[(k+1) % 3]
            ring, = [r for r in rings if {r[1], r[5]} == {a,b}]
            if ring[1] != a:
                ring = [o] + list(reversed(ring[1:]))
            extra = [v[0] for v in self.read(ring[3]).values() if v[0] not in ring]
            if not extra:
                return "missing_reference"
            stars.append(ring)
            tips.append(extra[0])
        owners = set(tips).union(*stars)
        if len(owners) != 16:
            return "identified_owners"
        neighbours = [[stars[i-1][4], stars[i][2]] for i in range(3)]
        assert all({v[0] for v in self.read(a).values()} == {o,*n}
                   for a, n in zip(leaves, neighbours, strict=True))
        return dict(o=o, leaves=leaves, ranks=ranks, slots=spokes, arms=neighbours,
                    rings=stars, tips=tips, owners=sorted(owners))

    def layers(self):
        layer, visited, distance = {self.origin}, {self.origin}, 0
        while layer:
            yield distance, sorted(layer)
            layer = {v[0] for u in layer for v in self.read(u).values()} - visited
            visited.update(layer)
            distance += 1

    def survey(self):
        chosen, skipped = [], Counter()
        full, support = 0, set()
        for distance, layer in self.layers():
            for u in layer:
                form = self.star(u)
                if isinstance(form, str):
                    skipped[form] += 1
                    continue
                full += 1
                if len(chosen) < 3 and not support.intersection(form["owners"]):
                    chosen.append(dict(distance=distance, **form))
                    support.update(form["owners"])
                if self.level == 202 and len(chosen) == 3:
                    break
            if self.level == 202 and len(chosen) == 3:
                break
        graph = nx.Graph()
        if len(chosen) > 1:
            for dist, layer in self.layers():
                if dist > 3*max(s["distance"] for s in chosen)+2:
                    break
                for u in layer:
                    graph.add_edges_from((u, v[0]) for v in self.read(u).values())
        routes = []
        for a, b in combinations(chosen, 2):
            u, v = a["o"], b["o"]
            # Break ties by lexicographic owner sequence, independently of the pulse.
            dist = nx.single_source_shortest_path_length(graph, v)
            path = [u]
            while path[-1] != v:
                x = path[-1]
                path.append(min(y for y in graph[x] if dist[y] == dist[x]-1))
            support.update(path)
            routes.append(path)
        records = []
        for u in sorted(support):
            i = self.index(u)
            records.append([u, int(self.rows[i,0]), [[s,*v] for s,v in self.read(u).items()]])
        return dict(level=self.level, manifest=self.manifest, origin=self.origin, inspected=sum(skipped.values())+full,
                    complete=full, failures=dict(skipped), stations=chosen, paths=routes, records=records)


def collect(archive=None):
    data = {str(level): Wiring(level, archive).survey() for level in range(1,5)}
    if archive:
        data["202"] = Wiring(202, archive).survey()
    return dict(release=RELEASE, levels=data)


def encode(data):
    return json.dumps(data, separators=(',',':'))+'\n'


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", type=Path)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    got = collect(args.archive)
    if args.verify:
        old = json.loads((HERE/"stations.json").read_text())
        if args.archive is None:
            old["levels"].pop("202")
        assert encode(got) == encode(old)
    else:
        print(encode(got), end="")
