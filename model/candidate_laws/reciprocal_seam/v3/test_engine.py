"""Regressions for native abstentions, equal-length routes and archived v3 journals."""
import json
from unittest import TestCase

import numpy as np

from ..experiments.causal_order import versioned_repair as reference
from .engine import native_inputs, simulate


class VersionedJournalTest(TestCase):
    def test_multiple_declined_slots_are_not_tied_appointments(self):
        graph = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]], dtype="<u4")
        reverse = np.array([[list(graph[j]).index(i) for j in row] for i, row in enumerate(graph)])
        rows = np.zeros((4, 48), dtype=np.uint8)
        rows[:, 0] = [0, 1, 2, 0]
        rows[:, 4:7] = 3 << 4
        rows[:2, 7] = rows[:2, 8] = 1
        rows[0, 4], rows[1, 4] = 4, 1
        self.assertEqual(native_inputs(graph, reverse, rows),
                         ([[(0, 1)], [(0, 0)], [], []], [0, 1, 2, 0]))
        rows[1, 4] = 0
        with self.assertRaises(ValueError):
            native_inputs(graph, reverse, rows)

    def test_equal_routes_choose_lowest_receiver_slot_and_isolated_owner_seals(self):
        ports = [[(2, 1), (0, 2)], [(0, 0), (2, 3)], [(0, 3), (1, 0)], [(0, 1), (1, 2)], []]
        loads = [2, 1, 0, 2, 1]
        runs = [simulate(ports, loads, observer=0, schedule=s) for s in ("ascending", "descending", "distance", 42)]
        self.assertEqual(len({r["journal_sha256"] for r in runs}), 1)
        for r in runs:
            self.assertEqual(r["observer_journal"]["versions"][1]["deliveries"],
                             [{"port_slot": 0, "supplier": 2, "supplier_version": 1, "readings": [[3, 2]]}])
        self.assertEqual(simulate(ports, loads, observer=4)["observer_journal"],
                         {"owner": 4, "initial_load": 1, "productive_updates": 0, "seal_version": 1,
                          "versions": []})

    def test_registered_extension_is_preserved(self):
        ports, loads, _ = reference.pilot()
        prior = json.loads((reference.HERE / "versioned_repair_results.json").read_text())
        direct = simulate(ports, loads, schedule="ascending")
        compiled = simulate(ports, loads)
        self.assertEqual(direct["reference_journal_sha256"], prior["journal_sha256"])
        self.assertEqual(direct["journal_sha256"], compiled["journal_sha256"])
        self.assertEqual(compiled["productive_updates"], prior["material_preserving_record_updates"])
