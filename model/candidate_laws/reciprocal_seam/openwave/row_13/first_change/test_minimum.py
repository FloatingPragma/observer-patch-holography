"""Check the attaining gates with actual signed exchanges on enrolled paths."""

import unittest
import json
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.first_change import (
    minimum as a,
)
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS as Q, swap_term


def swap(x, flux, u, v):
    i, j = sorted((u, v))
    z = swap_term(x[i], x[j], flux[i, j])
    x[i], x[j], flux[i, j] = z.left, z.right, z.flux


def transpositions(g, source, target):
    x = dict(source)
    ops = []
    for v in sorted(g):
        if Q[x[v]] == target[v]:
            continue
        u = next(i for i in g if i > v and Q[x[i]] == target[v])
        path = nx.shortest_path(g, v, u)
        links = list(zip(path, path[1:]))
        ops += links + links[-2::-1]
        x[v], x[u] = x[u], x[v]
    return ops


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m, cls.data = a.families()
        cls.g = cls.m.graph
        cls.edges = sorted(tuple(sorted(e)) for e in cls.g.edges)
        cls.results = json.loads((a.HERE / "result.json").read_text())

    def test_live(self):
        # Each whole gate has a fixed permutation on its local charge subspace.
        for k, X in self.data.items():
            for gate in self.results["families"][k]["controls"]:
                u, v = gate["centres"]
                phi = np.zeros(80, dtype=int)
                phi[u], phi[v] = 1, -1
                gradient = {(i, j): int(phi[i] - phi[j]) for i, j in self.edges}
                T = nx.Graph([pair for pair, value in gradient.items() if value])
                self.assertTrue(nx.is_tree(T))
                self.assertEqual(len(T.edges), gate["width"])
                z = nx.laplacian_matrix(self.g, nodelist=range(80)).toarray() @ phi
                count = 0
                instructions = None
                for q in X:
                    if sorted(q + z) != sorted(q):
                        continue
                    count += 1
                    src = {i: {0: 0, -3: 5, 1: 1}[int(q[i])] for i in self.g}
                    if instructions is None:
                        instructions = transpositions(T, src, q + z)
                    # Transport colour identities and distinguish a neutral from a vacancy.
                    for n, i in enumerate(np.flatnonzero(q == 1)):
                        src[int(i)] = 1 + n % 3
                    for upper in np.flatnonzero(q == 0)[:2]:
                        src[int(upper)] = 4
                    self.assertEqual(
                        sorted(src.values()), [0] * 70 + [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
                    )
                    x = dict(src)
                    flux = dict.fromkeys(self.edges, 0)
                    for i, j in instructions:
                        swap(x, flux, i, j)
                    self.assertEqual(flux, gradient)
                    np.testing.assert_array_equal([Q[x[i]] for i in range(80)], q + z)

                    def energy(stock):
                        return self.m.work(
                            tuple(
                                tuple(i for i in self.g if Q[stock[i]] == charge)
                                for charge in (1, -3)
                            )
                        )

                    price = a.F(gate["price"])
                    self.assertIn(price, [a.F(-1, 18), 0, a.F(1, 18)])
                    lo, hi = max(0, price), max(0, -price)
                    self.assertEqual(energy(src) + lo, energy(x) + hi)
                    for i, j in reversed(instructions):
                        swap(x, flux, i, j)
                    self.assertEqual(src, x)
                    self.assertFalse(any(flux.values()))
                self.assertEqual(count, gate["count"])

    def test_neutral(self):
        for p, i, path in [(0, 18, [11, 8, 4, 7]), (1, 0, [10, 13, 33, 74])]:
            x = dict.fromkeys(range(80), 0)
            x.update(zip((*a.c.PATH, a.c.PROBE), a.c.word(a.c.KEYS[i], p), strict=True))
            groups = [[6, 9, 11], [10, 36, 39], [38, 77, 57]]
            self.assertTrue(nx.is_connected(self.g.subgraph(sum(groups, []))))
            self.assertEqual(x[path[0]], 4)
            flux = dict.fromkeys(self.edges, 0)
            for u, v in zip(path, path[1:]):
                self.assertEqual(x[v], 0)
                swap(x, flux, u, v)
            self.assertFalse(any(flux.values()))
            final = [[path[-1] if t == path[0] else t for t in r] for r in groups]
            self.assertTrue(all(nx.is_connected(self.g.subgraph(t)) for t in final))
            self.assertEqual(
                nx.number_connected_components(self.g.subgraph(sum(final, []))), 2
            )

    def test_bridge(self):
        # A changed preparation on the same chart permits a single charged swap.
        q = self.data["14_positive"][0].copy()
        q[12], q[78] = -3, 0
        self.assertEqual(q[16], 0)
        x = {i: {0: 0, -3: 5, 1: 1}[int(q[i])] for i in self.g}
        flux = dict.fromkeys(self.edges, 0)
        swap(x, flux, 12, 16)
        self.assertEqual(flux[12, 16], 3)

        def price(y):
            return a.F(int(y.astype(object) @ self.m.exact @ y), 18 * self.m.den)

        self.assertEqual(
            price(q) - price(np.array([Q[x[i]] for i in range(80)])), a.F(1, 2)
        )

    def test_cuts(self):
        # Check every candidate through size 3 independently by graph connectivity.
        f, _ = a.c.launch.complete()
        got = set(a.supports(f, 3))
        index = {e: i for i, e in enumerate(f.edges)}
        # A proper support is the union of bonds. Every bond of at most
        # three edges contains a tree edge. Try all subsets of tree edges.
        tree = nx.minimum_spanning_tree(self.g)
        cuts = {}
        for e in list(tree.edges):
            temp = tree.copy()
            temp.remove_edge(*e)
            R = nx.node_connected_component(temp, e[0])
            cuts[e] = sum(1 << i for (u, v), i in index.items() if (u in R) != (v in R))
        bonds = []
        for k in [1, 2, 3]:
            for chosen in a.combinations(tree.edges, k):
                # XOR fundamental cuts, equal to the cut for a two-colouring
                # of the components separated by the selected tree edges.
                bits = 0
                for e in chosen:
                    bits ^= cuts[e]
                if bits.bit_count() <= 3:
                    bonds.append(bits)

        def sets(bits):
            return tuple(i for i in range(105) if bits & (1 << i))

        union = set(bonds)
        for b in bonds:
            union.update(b | v for v in list(union) if (b | v).bit_count() <= 3)
        self.assertEqual({sets(v) for v in union}, got)

    def test_edge_budget(self):
        self.assertEqual(nx.girth(self.g), 5)
        for k, r in self.results["families"].items():
            # Every tabulated small transition is covered by one of the
            # checked gate permutations, with no duplicate potential shifts.
            sizes = a.Counter()
            ids = set()
            for t in r["controls"]:
                if t["width"] > 5:
                    continue
                u, v = t["centres"]
                self.assertNotIn((u, v), ids)
                ids.add((u, v))
                T = nx.Graph(list(self.g.edges([u, v])))
                self.assertTrue(nx.is_tree(T))
                self.assertEqual(nx.diameter(T), 3)
                self.assertEqual(T.number_of_edges(), t["width"])
                sizes[t["width"], t["price"]] += t["count"]
            self.assertEqual(sizes, {(n, z): b for n, z, b in r["changes"]})
