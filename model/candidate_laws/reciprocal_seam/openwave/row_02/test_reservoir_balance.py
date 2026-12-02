"""Controls for the two compensators and their independent finite weights."""

from collections import Counter
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_02 import reservoir_balance as rb


class Compensators(unittest.TestCase):
    def test_isolated_bond_and_bounded_refusal(self):
        # This fixture has only the crossing edge in the energy. Compute its
        # load indicator directly, independently of the archived probe.
        def edge(q, model):
            return int({q[0], q[2]} == {0, 2})

        mixed, held, pointers = rb.switched_panel((0, 1, 2, 1), edge, "bond")
        self.assertEqual((mixed, held), (-1, 0))
        self.assertEqual(pointers[0, 1], ((1, 0, 1, 2), (3, 2)))
        self.assertEqual(pointers[1, 0], ((1, 0, 1, 2), (2, 3)))
        _, refused, full = rb.switched_panel((0, 1, 2, 1), edge, "bond", rb.MAX_WEIGHT)
        self.assertEqual(refused, 6)
        self.assertEqual(full[0, 1], ((0, 1, 2, 1), (rb.MAX_WEIGHT, rb.MAX_WEIGHT)))

    def test_selection_rejects_second_crossing_edge_and_nonunit_stock(self):
        peers = [{1, 2}, {0}, {0, 3}, {2}]
        stocks = [0, 1, 2, 1]

        def history(node):
            return stocks[node], stocks[node], []

        def select():
            counts = Counter()
            return list(rb.four_sites(history, peers, 1, 0, 2, counts)), counts

        self.assertEqual(select(), ([(0, 1, 2, 3)], {"eligible": 1}))
        peers[1].add(3)
        peers[3].add(1)
        self.assertEqual(select(), ([], {"additional_cross_edge": 1}))
        stocks[1] = 2
        self.assertEqual(select(), ([], {"nonunit_compensator": 1}))

    def test_additive_energy_and_context(self):
        # Unequal one-body energies may move both weights. Their mixed work
        # still vanishes. A second crossing bond changes the predicted contrast.
        def one_body(q, model):
            return q[0] + q[3]

        q = (0, 1, 2, 1)
        self.assertEqual(rb.switched_panel(q, one_body, "site")[0], 0)

        def two_bonds(q, model):
            return int({q[0], q[2]} == {0, 2}) + int({q[1], q[3]} == {0, 2})

        self.assertEqual(rb.switched_panel(q, two_bonds, "bond")[0], -2)

    def test_unregistered_apparatus_is_rejected(self):
        with self.assertRaises(ValueError):
            rb.switched_panel((0, 1, 2, 1), lambda q, m: 0, "unknown")


if __name__ == "__main__":
    unittest.main()
