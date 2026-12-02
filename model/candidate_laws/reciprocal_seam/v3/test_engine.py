"""Regressions for native abstentions, equal-length routes and archived v3 journals."""
import json
from pathlib import Path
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


class DefaultRunTest(TestCase):
    def test_the_main_candidate_is_compared_with_its_stored_complete_sphere(self):
        from model.executable_model import laws
        from ..coupled.native import PILOT_SEED
        from .runner import compare_with_stored, stored_run

        self.assertEqual(laws.main_candidate(), "reciprocal_seam")
        run = stored_run(2, PILOT_SEED)
        self.assertEqual(run["archive"], "level2-seed2026120113.npz")
        self.assertIsNone(stored_run(2, PILOT_SEED + 1))
        with np.load(Path(__file__).resolve().parent / "runs" / run["archive"], allow_pickle=False) as archive:
            rows = archive["primary_rows"]
        self.assertEqual(compare_with_stored(run, rows, run["journal_sha256"]),
                         {"archive": run["archive"], "primary_rows_match": True, "journal_match": True})
        self.assertFalse(compare_with_stored(run, rows, "0" * 64)["journal_match"])
        self.assertFalse(compare_with_stored(run, rows[::-1], run["journal_sha256"])["primary_rows_match"])

    def test_a_platform_whose_detector_table_differs_checks_the_archived_run(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from unittest.mock import patch
        from . import runner

        out = StringIO()
        with patch.object(runner, "release_table", return_value=None), redirect_stdout(out):
            self.assertEqual(runner.main([]), 0)
        report = json.loads(out.getvalue())
        self.assertEqual(report["method"], "archived material, every first arrival recomputed")
        self.assertEqual(report["stored_run"], {"archive": "level2-seed2026120113.npz",
                                                "primary_rows_match": True, "journal_match": True})
        self.assertEqual((report["journals"]["productive_updates"], report["journals"]["terminal_seals"]), (7540, 320))
