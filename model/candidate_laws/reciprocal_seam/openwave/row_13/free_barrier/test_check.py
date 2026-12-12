"""Cycle, reachability and booking checks independent of the modular filter."""

import json
import unittest
import networkx as nx
from . import barrier as b, check
from ..free_threshold import search
from ..coherent_exit.support import disjoint


class TestBarrier(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, cls.g = search.work.source()
        cls.m = search.work.Meter(cls.g)
        cls.result = json.loads((check.HERE / "receipt.json").read_text())

    def test_circulation(self):
        edges = list(self.g.edges)
        cycles = nx.cycle_basis(self.g)
        # An integer whose base-257 digits are all signed cycle currents.
        tags = {}
        for i, c in enumerate(cycles):
            for a, k in zip(c, c[1:] + c[:1]):
                e = tuple(sorted((a, k)))
                tags[e] = tags.get(e, 0) + (1 if a < k else -1) * 257**i
        self.assertEqual(len(cycles), 26)
        for name in ("neutral", "positive"):
            cnt = 0
            for row in self.d[name]["rows"]:
                q = dict.fromkeys(self.g, 0)
                q.update(zip(self.d[name]["sites"], row["q"]))
                for plan in disjoint([e for e in edges if q[e[0]] != q[e[1]]]):
                    if plan:
                        cnt += 1
                        self.assertNotEqual(
                            sum((q[y] - q[x]) * tags.get((x, y), 0) for x, y in plan), 0
                        )
            self.assertEqual(cnt, self.result[name]["counts"]["matchings"])

    def test_gradient_cut(self):
        for name in ("neutral", "positive"):
            r = self.d[name]
            for i, lower, peak in self.result[name]["peak_index_relaxed_nominal"]:
                q = dict(zip(r["sites"], r["rows"][i]["q"]))

                def work(z):
                    v = q | dict(zip(b.NODES, z))
                    return self.m.work(
                        tuple(tuple(a for a, k in v.items() if k == x) for x in (1, -3))
                    )

                base = work(b.SOURCE)
                pending = [b.SOURCE]
                seen = set()
                while pending:
                    z = pending.pop()
                    if z in seen:
                        continue
                    seen.add(z)
                    if (work(z) - base) * check.S >= lower:
                        continue
                    self.assertNotEqual(z, b.TARGET)
                    pending.extend(y for _, y, _ in b.moves(z))
                self.assertGreater(peak, lower)

    def test_transported_addresses(self):
        order = {k: k for k in b.NODES}
        for t in self.result["common"]["schedule"]:
            x, y = b.LINKS[t]
            order[x], order[y] = order[y], order[x]
        self.assertEqual([order[j] for j in (33, 35, 74)], [10, 11, 36])

    def test_replay(self):
        self.assertEqual(json.loads(json.dumps(check.run())), self.result)
