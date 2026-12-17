"""Regressions for native abstentions, equal-length routes and archived v3 journals."""
import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from .experiments.causal_order import versioned_repair as reference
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

    def test_registered_strict_receipt_predicts_reciprocal_current(self):
        from .electric import primary_comparisons, sharp_readings

        archive_path = Path(__file__).resolve().parent / "runs" / "level2-seed2026120113.npz"
        with np.load(archive_path, allow_pickle=False) as archive:
            graph, reverse, rows = (archive[name] for name in ("neighbors", "reverse", "primary_rows"))
            left, slot = np.argwhere((rows[:, 4:7] >> 4) == 1)[0]
            right = int(graph[left, slot])
            left_report, _, _ = primary_comparisons(graph, reverse, rows, observer=int(left))
            right_report, _, _ = primary_comparisons(graph, reverse, rows, observer=right)
        first = next(s["outward_flux"] for s in left_report["seams"] if s["peer"] == right)
        second = next(s["outward_flux"] for s in right_report["seams"] if s["peer"] == left)
        self.assertEqual(left_report["strict_seams"], 20)
        self.assertEqual(left_report["quiet_seams"], 391)
        self.assertEqual([(a["flux_change"], a["probability"]) for a in first],
                         [(-b["flux_change"], b["probability"]) for b in reversed(second)])
        self.assertEqual({abs(a["flux_change"]) for a in first}, {0, 3})
        self.assertEqual({a["probability"] for a in first}, {"1/2"})
        seen = set()
        for shot in range(16):
            reads = [sharp_readings(report, 2026120113, shot) for report in (left_report, right_report)]
            outward = next(s["outward_flux_change"] for s in reads[0]["seams"] if s["peer"] == right)
            inward = next(s["outward_flux_change"] for s in reads[1]["seams"] if s["peer"] == left)
            self.assertEqual(outward, -inward)
            seen.add(outward)
        self.assertEqual(seen, {a["flux_change"] for a in first})

    def test_closed_cut_and_reversible_face_update(self):
        from .electric import CHARGE_THIRDS, ElectricField, repair_terms

        field = ElectricField([(0, 1), (1, 2), (2, 0)], {(0, 2): -3}, faces=[(0, 1, 2)])
        term = next(t for t in repair_terms(6, 0) if t.right == 5)
        field.apply_term(0, 1, term)
        expected = {0: CHARGE_THIRDS[term.left], 1: CHARGE_THIRDS[term.right], 2: 3}
        self.assertEqual(field.divergence(), expected)
        original = field.boundary({0, 1})
        field.step()
        self.assertEqual(field.divergence(), expected)
        self.assertEqual(field.enclosed({0, 1}), -3)
        self.assertNotEqual(field.boundary({0, 1}), original)
        field.step(inverse=True)
        self.assertEqual(field.boundary({0, 1}), original)


class DefaultRunTest(TestCase):
    def test_the_v3_candidate_is_compared_with_its_stored_complete_sphere(self):
        from model.executable_model import laws
        from .coupled.native import PILOT_SEED
        from .runner import compare_with_stored, stored_run

        self.assertEqual(laws.main_candidate(), "reciprocal_seam_v5")
        run = stored_run(2, PILOT_SEED)
        self.assertEqual(run["archive"], "level2-seed2026120113.npz")
        self.assertIsNone(stored_run(2, PILOT_SEED + 1))
        with np.load(Path(__file__).resolve().parent / "runs" / run["archive"], allow_pickle=False) as archive:
            rows = archive["primary_rows"]
        self.assertEqual(compare_with_stored(run, rows, run["journal_sha256"]),
                         {"archive": run["archive"], "primary_rows_match": True, "journal_match": True})
        self.assertFalse(compare_with_stored(run, rows, "0" * 64)["journal_match"])
        self.assertFalse(compare_with_stored(run, rows[::-1], run["journal_sha256"])["primary_rows_match"])

    def test_the_electric_release_checks_terminal_bits_and_charge_draws(self):
        from .coupled.native import PILOT_SEED
        from .runner import compare_with_stored, stored_run
        from .runs.replay import verify_electric_sphere

        receipt = stored_run(2, PILOT_SEED)
        with np.load(Path(__file__).resolve().parent / "runs" / receipt["archive"], allow_pickle=False) as archive:
            arrays = dict(archive)
        rows = arrays["primary_rows"].copy()
        owner = np.flatnonzero((rows[:,22] == 1) & (rows[:,2] == 1))[0]
        rows[owner,31] ^= 1
        self.assertFalse(compare_with_stored(receipt, rows, receipt["journal_sha256"])["primary_rows_match"])
        self.assertEqual(verify_electric_sphere(arrays), receipt["electric_summary"]["electric_sha256"])
        arrays["electric"][owner,5] += 1
        with self.assertRaises(ValueError):
            verify_electric_sphere(arrays)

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
        self.assertEqual(report["electric_primary"]["strict_seams"], 20)
