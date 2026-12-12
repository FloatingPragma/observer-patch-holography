"""Offline cross-checks from deposited signed data and the independent sphere extract."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
import unittest

import networkx as nx
import numpy as np

from .measure import HERE


class Breakup(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads((HERE / "receipt.json").read_text())
        for n, digest in cls.saved["inputs"].items():
            assert sha256((HERE.parent / n).read_bytes()).hexdigest() == digest
        sphere = HERE.parents[2] / "runs/level1-seed2026120113.npz"
        assert sha256(sphere.read_bytes()).hexdigest() == cls.saved["sphere_sha256"]
        with np.load(sphere) as bank:
            n = bank["neighbors"].tolist()
            rows = bank["primary_rows"]
            ok = [
                {v for i, v in enumerate(row) if int(rows[u, 7]) & (1 << i)}
                for u, row in enumerate(n)
            ]
        cls.edges = sorted(
            (a, b) for a in range(80) for b in ok[a] if b > a and a in ok[b]
        )
        assert [list(x) for x in cls.edges] == cls.saved["edges"]
        cls.graph = nx.Graph(cls.edges)
        cls.D = np.zeros((80, 105))
        for j, (a, b) in enumerate(cls.edges):
            cls.D[a, j], cls.D[b, j] = 1, -1
        cls.G = np.linalg.inv(cls.D @ cls.D.T + np.ones((80, 80)) / 80)
        # Trace the complete chart on committed local corner orders.
        graph = nx.Graph()
        for a, row in enumerate(n):
            for b in row:
                graph.add_edge((a, b), (b, n[b][(n[b].index(a) + 1) % 3]))
                if b not in cls.graph[a]:
                    graph.add_edge((a, b), (b, a))
        cells = list(nx.connected_components(graph))
        cls.area = np.array([len(c) / 6 for c in cells])
        cls.C = np.array(
            [
                [int((a, b) in cell) - int((b, a) in cell) for cell in cells]
                for a, b in cls.edges
            ]
        )
        assert np.all(cls.D @ cls.C == 0)
        cls.outcomes = (cls.saved["neutral"], cls.saved["positive"])

    def test_static(self):
        for record in self.outcomes:
            for key, w in record["static"].items():
                v = np.zeros(80, dtype=int)
                v[w["negative"]] = -1
                current = self.D.T @ v
                q = self.D @ current
                self.assertEqual(sum(current**2), 6)
                self.assertEqual(set(np.flatnonzero(q == 1)), set(w["positive"]))
                self.assertTrue(all(q[i] == -3 for i in w["negative"]))
                support = sum(w["groups"], [])
                self.assertEqual(len(set(support + [w["probe"]])), 10)
                self.assertEqual(
                    nx.is_connected(self.graph.subgraph(support)), key == "joined"
                )
                self.assertEqual(sum(q[support]), record["charge"] * 3)
                self.assertEqual(q[w["probe"]], -3 * record["charge"])
                self.assertEqual(
                    sorted(sum(q[t]) for t in w["groups"]),
                    [-1, 2, 2] if record["charge"] else [-1, -1, 2],
                )

    def test_every_witness(self):
        for data in self.outcomes:
            sites = data["sites"]
            r = float(F(data["residual_radius"]))
            self.assertEqual(len({tuple(w["q"]) for w in data["rows"]}), 81)
            for row in data["rows"]:
                q = np.zeros(80)
                q[sites] = row["q"]
                grad = self.D.T @ self.G @ q
                self.assertAlmostEqual(grad @ grad / 18, float(F(row["gradient"])), 12)
                for kind in ("pinned", "mobile"):
                    arm = row[kind]
                    if "steps" not in arm:
                        continue
                    e = grad.copy()
                    b = np.zeros(27)
                    err = 0
                    slots = sites.copy()
                    for (x, y), wait in zip(
                        arm["steps"],
                        arm.get("waits", [0] * len(arm["steps"])),
                        strict=True,
                    ):
                        if kind == "pinned":
                            self.assertNotIn(sites[-1], (x, y))
                        for _ in range(wait):
                            b -= self.C.T @ e / (3 * self.area)
                            e += self.C @ b / 3
                        labels = dict(zip(slots, row["q"]))
                        dx = labels.get(y, 0) - labels.get(x, 0)
                        slots = [x if p == y else y if p == x else p for p in slots]
                        e[self.edges.index((x, y))] += dx
                        actual = np.zeros(80)
                        actual[slots] = row["q"]
                        np.testing.assert_allclose(self.D @ e, actual, atol=1e-12)
                        err += abs(dx) * r / 9
                        price = (
                            e @ e
                            + (b * self.area) @ b
                            - e @ self.C @ b / 3
                            - grad @ grad
                        ) / 18
                        self.assertLessEqual(price + err, 1e-12)
                        if arm["fate"] == "zero":
                            self.assertEqual(dx, 0)
                    self.assertEqual(slots, arm["final"])
                    self.assertFalse(nx.is_connected(self.graph.subgraph(slots[:9])))

    def test_blocked_and_open(self):
        for s, data in enumerate(self.outcomes):
            for kind, number in (("pinned", 11), ("mobile", 6)):
                fates = Counter(z[kind]["fate"] for z in data["rows"])
                self.assertEqual(fates, data["summary"][kind]["counts"])
                self.assertEqual(
                    fates["barrier"] + fates["reversal_only"], 0 if s else number
                )
                for z in data["rows"]:
                    arm = z[kind]
                    if arm["fate"] != "barrier":
                        continue
                    q = np.zeros(80)
                    q[data["sites"]] = z["q"]
                    if kind == "pinned":
                        forbidden = {data["sites"][-1]}
                    else:
                        forbidden = set()
                    free = self.graph.subgraph(set(np.flatnonzero(q == 0)) - forbidden)
                    # No zero-current occupant can enlarge this footprint.
                    for a in data["sites"][:9]:
                        if q[a] == 0:
                            self.assertLessEqual(
                                nx.node_connected_component(free, a),
                                set(data["sites"][:9]),
                            )
                    if not forbidden:
                        self.assertFalse(
                            set(nx.node_connected_component(free, data["sites"][-1]))
                            & set(data["sites"][:9])
                        )
                    dx = -(self.D.T @ q)
                    grad = self.D.T @ self.G @ q
                    estimate = (dx**2 + 2 * grad * dx) / 18 - abs(dx) * float(
                        F(data["residual_radius"])
                    ) / 9
                    best = min(
                        cost
                        for cost, d, e in zip(estimate, dx, self.edges)
                        if d and not forbidden.intersection(e)
                    )
                    self.assertAlmostEqual(best, float(F(arm["low"])), 12)
                    self.assertGreater(best, 1e-6)

    def test_arbitrary_wait_control(self):
        C = self.C
        evals, U = np.linalg.eigh(C @ np.diag(1 / self.area) @ C.T)
        self.assertEqual(np.count_nonzero(evals > 1e-6), 26)
        i = self.edges.index((9, 37))
        c = self.saved["neutral"]["closed_pair"]
        for entry in c["nonreturn_exits"]:
            j = self.edges.index(tuple(entry["edge"]))
            x = abs(U[i, -26:] * U[j, -26:]).sum()
            self.assertLess(x, float(F(entry["spectral_upper"])))
            self.assertGreater(float(F(entry["total_lower"])), 0.001)
        v = np.zeros(105)
        v[i] = 1
        b = np.zeros(27)
        for n in range(33):
            expected = U @ (
                U[i] * np.cos(n * np.arccos(np.clip(1 - evals / 18, -1, 1)))
            )
            np.testing.assert_allclose(v - C @ b / 6, expected, atol=2e-12)
            b -= C.T @ v / (3 * self.area)
            v += C @ b / 3

    def test_local_moment_extrema(self):
        # Separately price local distributions as the energy of the mean
        # plus the three within-group variances. Choose all unordered triples
        # first, then try each minority, independent of threshold rounding.
        for s, data in enumerate(self.outcomes):
            p = data["sites"][-1]
            triples = [
                t
                for t in combinations(set(range(80)) - {p}, 3)
                if sum(self.graph.has_edge(*e) for e in combinations(t, 2)) >= 2
            ]
            ne = np.zeros((len(triples), 80))
            for i, t in enumerate(triples):
                ne[i, list(t)] = 1
            K = ne @ self.G @ ne.T
            adj = ne @ np.abs(self.D)
            close = adj @ adj.T > 0
            free = ne @ ne.T == 0
            probe = -3 * s * self.G[:, p]

            def costs(z):
                loc = z / 3
                spread = (1 - loc) ** 2
                # Deviations in each group permute (1,1,-2)*(1-loc).
                variance = spread * (3 * ne @ self.G.diagonal() - K.diagonal())
                return loc**2 * K.diagonal() + variance + 2 * loc * (ne @ probe)

            a, b = (-1, 2) if s else (2, -1)
            ca, cb = costs(a), costs(b)
            best = np.full(3, 1000.0)
            counts = np.zeros(3, int)
            for i in range(len(triples)):
                j, k = np.where(np.triu(free & free[i][None, :] & free[i][:, None], 1))
                rows = ca[i] + cb[j] + cb[k] + 9 * s * self.G[p, p]
                rows += 2 / 9 * (a * b * (K[i, j] + K[i, k]) + b * b * K[j, k])
                links = close[i, j].astype(int) + close[i, k] + close[j, k]
                for ix, allowed in enumerate((links >= 2, links < 2, links == 0)):
                    counts[ix] += allowed.sum()
                    best[ix] = min(best[ix], rows[allowed].min(initial=1000.0) / 18)
            for n, key in enumerate(("joined", "split", "three")):
                actual = data["local_moment_comparison"][key]
                self.assertEqual(counts[n], actual["count"])
                self.assertAlmostEqual(best[n], float(F(actual["work"])), 11)


if __name__ == "__main__":
    unittest.main()
