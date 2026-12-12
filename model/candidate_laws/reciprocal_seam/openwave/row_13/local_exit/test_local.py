"""Independent checks on degeneracy chains and compact electric translations."""

from pathlib import Path
import json
import unittest

import networkx as nx
import numpy as np

from . import check


class TestLocal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d, cls.g = check.search.work.source()
        cls.m = check.search.work.Meter(cls.g)

    def test_chain(self):
        # Three stars in series. No five-edge jump directly from first to last.
        states = [
            ((6, 9, 11, 36, 39, 78), (10, 37)),
            ((6, 11, 20, 36, 37, 79), (10, 78)),
            ((6, 11, 36, 76, 77, 78), (10, 79)),
        ]
        self.assertEqual(len(set(map(self.m.work, states))), 1)
        self.assertEqual(check.shell(self.m, states[0], states, 5), set(states))
        self.assertEqual(check.shell(self.m, states[0], states[::2], 5), {states[0]})
        self.assertEqual(check.shell(self.m, states[0], states, 4), {states[0]})

    def test_gradient(self):
        inc = (
            nx.incidence_matrix(
                self.g,
                nodelist=list(range(80)),
                edgelist=sorted(self.g.edges),
                oriented=True,
            )
            .toarray()
            .astype(int)
        )
        for a, b, count in [
            (71, 68, 3),
            (9, 11, 5),
            (37, 78, 5),
            (10, 33, 6),
            (6, 4, 6),
        ]:
            y = inc[b] - inc[a]
            self.assertEqual(np.count_nonzero(y), count)
            for cycle in nx.cycle_basis(self.g):
                field = {(i, j): x for (i, j), x in zip(sorted(self.g.edges), y)}
                self.assertEqual(
                    sum(
                        field.get((i, j), 0) - field.get((j, i), 0)
                        for i, j in zip(cycle, cycle[1:] + cycle[:1])
                    ),
                    0,
                )
            self.assertEqual(y @ y, 6 if count != 5 else 8)
        # Exchanging just the middle lower with the vacant connector fails.
        q = self.d["neutral"]["rows"][2]["q"]
        self.assertEqual(q[3], -3)
        self.assertNotEqual(
            2
            * 3
            * int(
                (self.m.exact[10] - self.m.exact[13])[self.d["neutral"]["sites"]]
                @ np.array(q)
            )
            + 9 * self.m.den,
            0,
        )

    def test_receipt(self):
        report = json.loads((Path(__file__).parent / "receipt.json").read_text())
        for p, name in enumerate(["neutral", "positive"]):
            actual = check.trials(self.g, self.m, self.d[name], p)
            self.assertEqual(actual, report[name]["gates"])
            self.assertEqual(actual["words"]["six_edge_three"], 3)
            self.assertEqual(actual["words"]["five_edge_control"], [12, 6][p])
