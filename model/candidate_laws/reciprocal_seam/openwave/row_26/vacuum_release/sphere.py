"""Stationary c5 field, freely exchanged packet and measured impulse response."""

from collections import defaultdict
from hashlib import sha256
from math import factorial
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

from ...row_29.forced_step.forced_step import SEED, archive, sphere_chart
from .boundary import HEIGHT, KAPPA, TAGS, response

HERE = Path(__file__).resolve().parent


class Survey:
    def __init__(self, level):
        self.g, self.back, m = archive(level)
        self.full = sphere_chart("All", "c2", self.g, self.back, np.ones_like(m, bool))
        self.level = level
        k = self.k = 2**level
        self.dual = dual = nx.Graph()
        self.faces = faces = defaultdict(set)
        for i, pair in enumerate(self.full.sides):
            a, b = (v for v, _ in pair)
            dual.add_edge(a, b, bond=i)
            for j in self.full.seams[i]:
                faces[j].update((a, b))
        pent = [i for i in dual if dual.degree(i) == 5]
        p = min(pent)
        dp = nx.single_source_shortest_path_length(dual, p)
        q = min(j for j in pent if dp[j] == k)
        dq = nx.single_source_shortest_path_length(dual, q)
        r = min(j for j in pent if dp[j] == dq[j] == k)
        dr = nx.single_source_shortest_path_length(dual, r)
        self.poles = (p, q, r)
        self.dp = dp
        self.tri = {
            i: (dq[i] - dr[i], dp[i]) for i in dual if dp[i] + dq[i] + dr[i] == 2 * k
        }
        assert len(self.tri) == (k + 1) * (k + 2) // 2
        self.reverse = {v: u for u, v in self.tri.items()}
        assert len(self.tri) == len(self.reverse)
        self.coords = {
            i: (sum(self.tri[j][0] for j in f) // 3, sum(dp[j] for j in f))
            for i, f in faces.items()
            if f <= self.tri.keys()
        }
        # The cut row at distance k forms a single cycle. Keep one dual
        # contact out of the spanning path, retaining connected owners.
        row = dual.subgraph(i for i in dual if dp[i] == k)
        out = [
            row[a][b]["bond"] for a, b in nx.bfs_edges(row, q, sort_neighbors=sorted)
        ]
        assert len(out) == 5 * k - 1 and len(row.edges) == 5 * k
        self.cuts = {"whole": [], "point": [self.bond(k)], "row": out}

    def bond(self, n):
        i = n % 2
        return self.dual[self.reverse[i - 2, n]][self.reverse[i, n]]["bond"]

    def packet(self, n):
        p, q = sorted(self.full.seams[self.bond(n)], key=lambda i: self.coords[i][1])
        x = self.coords[p][0]
        assert self.coords[p] == (x, 3 * n - 1) and self.coords[q] == (x, 3 * n + 1)

        def look(v, coords):
            (a,) = [int(i) for i in self.g[v] if self.coords.get(i) == coords]
            return a

        return look(p, (x - 1, 3 * n - 2)), p, q, look(q, (x + 1, 3 * n + 2))

    def chart(self, source):
        mask = np.ones_like(self.g, bool)
        for i in self.cuts[source]:
            a, b = self.full.seams[i]
            mask[a, self.g[a] == b] = False
            mask[b, self.g[b] == a] = False
        ch = sphere_chart("Level " + str(self.level), source, self.g, self.back, mask)
        assert len(ch.owners) == len(self.g) and ch.faces == self.full.faces - len(
            self.cuts[source]
        )
        return ch, sha256(mask.astype(np.uint8).tobytes()).hexdigest()


class Vacuum:
    def __init__(self, chart):
        self.chart = chart
        self.graph = nx.Graph(chart.seams)
        ii, jj, vv = zip(
            *[(i, j, s) for j, face in enumerate(chart.curl) for i, s in face.items()]
        )
        self.c = coo_matrix(
            (vv, (ii, jj)), shape=(len(chart.seams), chart.faces)
        ).tocsr()
        self.a = np.array(chart.areas, float)
        d = np.sqrt(self.a)
        lam, U = eigh((self.c.T @ self.c).toarray() / d[:, None] / d[None, :])
        assert abs(lam[0]) < 1e-9 < lam[1] and lam[-1] < 9 + 1e-9
        lam = lam[1:]
        w = np.sqrt(lam * (1 - lam / 36))
        self.modes = U[:, 1:] / d[:, None] / np.sqrt(lam * w)[None, :]
        self.energy = float(w.sum() / 2)
        self.seen = {}

    def kick(self, a, b):
        edge = tuple(sorted((a, b)))
        if edge not in self.seen:
            row = self.c[self.chart.index[edge]]
            self.seen[edge] = (row @ self.modes)[0]
        return self.seen[edge] if a < b else -self.seen[edge]

    def release(self, path):
        vectors = [self.kick(i, j) for i, j in zip(path, path[1:])]
        costs = [
            float(v @ v)
            for v in (*vectors, vectors[0] + vectors[1], vectors[1] + vectors[2])
        ]
        return {str(q): response(costs, q) for q in TAGS}

    def clock_ruler(self, s, n):
        """Number of field records to the first changed face on a matched copy."""
        i = s.bond(n)
        j = self.chart.index[s.full.seams[i]]
        if max(self.a) > 1:  # the entire row or one missing edge
            receiver = int(self.a.argmax())
        else:
            receiver = s.reverse[0, s.k]
        # Keep the same original side of the central contact under all masks.
        original = min(f for f, _ in s.full.sides[i])
        sign = dict(s.full.sides[i])[original]
        (source,) = [f for f, sense in self.chart.sides[j] if sense == sign]
        assert set(self.chart.curl[source]) or self.chart.faces == 1
        shift = dict(self.chart.curl[source])
        E = np.zeros(len(self.chart.seams))
        E[list(shift)] = list(shift.values())
        B = np.zeros(self.chart.faces)
        for tick in range(1, s.k + 2):
            B -= (self.c.T @ E) / (3 * self.a)
            E += self.c @ B / 3
            if B[receiver]:
                break
        assert tick == s.k - n
        return dict(launch=source, listener=receiver, first=tick, contrast=B[receiver])


def history(edge, a, b):
    """Net oriented kick on an edge, retaining all closed-loop histories."""
    e = tuple(sorted((a, b)))
    counts = dict(edge)
    counts[e] = counts.get(e, 0) + (1 if a < b else -1)
    if not counts[e]:
        del counts[e]
    return tuple(sorted(counts.items()))


def dwell(s, vac, row, t=1 / 32, order=7):
    """Read the unconditioned position histogram. No photon cutoff."""
    seed = s.packet(row)
    at = {(v, ()): 0.5 + 0j for v in seed}
    paths = defaultdict(lambda: defaultdict(complex))
    for j in range(order + 1):
        after = defaultdict(complex)
        for (v, steps), amplitude in at.items():
            # Every term through this degree sees an identical diagonal.
            assert vac.graph.degree(v) == 3
            paths[v][steps] += amplitude
            if j < order:
                for w in vac.graph[v]:
                    after[w, history(steps, v, w)] += amplitude * 0.5j * t / (j + 1)
        at = after
    records = {q: defaultdict(float) for q in TAGS}
    for v, leaves in paths.items():
        ruler = sum(s.dp[j] for j in s.faces[v]) - 3 * row
        z = np.zeros((len(leaves), len(vac.modes) - 1))
        for k, path in enumerate(leaves):
            for (a, b), d in path:
                z[k] += d * vac.kick(a, b)
        g = z @ z.T
        d2 = np.diag(g)[:, None] + np.diag(g)[None, :] - 2 * g
        c = np.array(list(leaves.values()))
        for q in TAGS:
            probability = np.vdot(c, np.exp(-q * q * d2 / (4 * KAPPA)) @ c)
            assert abs(probability.imag) < 1e-13 and probability.real >= -1e-15
            records[q][ruler] += float(probability.real)
    # In the interaction picture the hopping norm is at most 3/2.
    remainder = (1.5 * t) ** (order + 1) / factorial(order + 1)
    envelope = (2 + remainder) * remainder
    readings = {}
    for q, bank in records.items():
        assert abs(sum(bank.values()) - 1) < envelope + 2e-14
        shift = HEIGHT * sum(k * v for k, v in bank.items()) / 3
        readings[str(q)] = dict(
            shift=shift, probabilities={str(k): v for k, v in sorted(bank.items())}
        )
    return dict(
        packet=seed,
        time=t,
        order=order,
        term_count=sum(map(len, paths.values())),
        total_variation_bound=envelope,
        shift_error_bound=3 * HEIGHT * s.k * envelope,
        readings=readings,
    )


def compute(level):
    s = Survey(level)
    manifest = (HERE.parents[2] / "runs/manifest.json").read_bytes()
    data = json.loads(manifest)
    assert data["release"] == "20261203-electric-seams-v1"
    run = next(z for z in data["runs"] if z["level"] == level and z["seed"] == SEED)
    table = {}
    for source in s.cuts:
        ch, digest = s.chart(source)
        vac = Vacuum(ch)
        records = {}
        for j in range(3, s.k - 1):
            packet = s.packet(j)
            for v in packet:
                assert vac.graph.degree(v) == 3
                assert sum(
                    sum(s.dp[f] for f in s.faces[k]) for k in vac.graph[v]
                ) == 3 * sum(s.dp[f] for f in s.faces[v])
            records[str(j)] = dict(
                packet=packet,
                pole_depth=j,
                row_depth=s.k - j,
                pulse=vac.clock_ruler(s, j),
                tags=vac.release(packet),
            )
        trace = [dwell(s, vac, j) for j in (9, 11)] if level == 4 else []
        table[source] = dict(
            chart_hash=digest,
            closed=len(s.cuts[source]),
            vacuum_energy=vac.energy,
            traces=trace,
            readings=records,
        )
    signs = {}
    for source in ("row", "point"):
        contrast = []
        for j, baseline in table["whole"]["readings"].items():
            changed = table[source]["readings"][j]
            diff = {
                k: v["inward"] - changed["tags"][k]["inward"]
                for k, v in baseline["tags"].items()
            }
            contrast.append(dict(pole_depth=int(j), toward_row=diff))
        signs[source] = contrast
    return dict(
        level=level,
        seed=SEED,
        poles=s.poles,
        manifest_sha256=sha256(manifest).hexdigest(),
        release=data["release"],
        sphere_sha256=run["archive_sha256"],
        charts=table,
        matched=signs,
    )
