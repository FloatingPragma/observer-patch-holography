import base64
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia import capture


class PairCapture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((capture.HERE/"capture-observations.json").read_text())

    def test_measurement_distinguishes_the_reactive_separated_pair(self):
        rows = capture.read(self.data)
        for label, changed in (("d2-pi", 8192), ("d3-pi", 0)):
            trial = f"l202-4293383343-capture-{label}-4-hold-current-full-0"
            row = rows[trial][1]
            self.assertEqual(row[0], 0)
            self.assertEqual(row[2], 0)
            self.assertEqual(row[11], changed)
        census = capture.census(rows)
        self.assertEqual(census["joint_exposures"], 3240*8192)
        self.assertEqual(census["forbidden_joint_events"], 0)

    def test_ordinary_adjacent_counts_cannot_replace_the_joint_receiver(self):
        rows = capture.read(self.data)
        row = rows["l202-4293383343-capture-d2-pi-4-hold-current-full-0"][1]
        row[10], row[11] = row[11], row[10]
        with self.assertRaisesRegex(ValueError, "joint"):
            capture.census(rows)

    def test_outgoing_projectors_and_inactive_weight_have_independent_checks(self):
        trial = "l202-4293383343-capture-d2-pi-4-hold"
        for column, value, receiver, message in ((4, 0, "current-full", "Outgoing stock"),
                                                 (5, 8192, "current-full", "Outgoing stock"),
                                                 (7, 1, "idle", "Inactive receiver")):
            with self.subTest(column=column):
                rows = capture.read(self.data)
                rows[f"{trial}-{receiver}-0"][1][column] = value
                with self.assertRaisesRegex(ValueError, message):
                    capture.census(rows)

    def test_booked_trial_lookup_authenticates_the_count_deposit(self):
        altered = self.data.copy()
        key = "counts_u16le_base64"
        counts = bytearray(base64.b64decode(altered[key]))
        counts[0] ^= 1
        altered[key] = base64.b64encode(counts).decode()
        trial = next(iter(capture.read(altered)))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/"capture-observations.json").write_text(json.dumps(altered), encoding="utf-8")
            (path/"capture.json").write_bytes((capture.HERE/"capture.json").read_bytes())
            with patch.object(capture, "HERE", path), patch("sys.argv", ["capture", "--trial", trial]):
                with self.assertRaisesRegex(ValueError, "registered digest"):
                    capture.main()

    def test_slot_binding_rejects_a_rewired_external_seam(self):
        data = copy.deepcopy(self.data)
        data["fixture_gateways"]["4293383343"][0][1] = None
        with self.assertRaisesRegex(ValueError, "external gateways"):
            capture.route_check(data)

    def test_long_range_term_is_dark_on_pi_and_visible_between_momenta(self):
        for n in (18, 24, 30):
            _, change, index = capture.operators(n)
            np.testing.assert_allclose(change @ capture.separation(n,n//2,2,index), 0., atol=1e-12)
        control = capture.interference(self.data)
        native, other = control["native_born"], control["alternative_born"]
        self.assertGreater(native[0]-other[0], .75)
        self.assertEqual(native, [other[1],other[0],other[2]])
        mixture = control["dephased_born_both_generators"]
        self.assertEqual(mixture[0], mixture[1])
        self.assertAlmostEqual(sum(mixture),1.)
        for row in control["seeded_coherent_readers"]:
            self.assertEqual(sum(row["native"]),4096)
            self.assertEqual(sum(row["alternative"]),4096)
            self.assertGreater(row["native"][0],row["native"][1])
            self.assertGreater(row["alternative"][1],row["alternative"][0])
