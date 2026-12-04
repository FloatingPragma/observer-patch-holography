"""Verify the stored chart, held response and independent face-gain inversion."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import DuplicateKeyError
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer import tomography as reader
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer.face_gains import recover


class TomographyTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native = json.loads((reader.HERE / "native.json").read_bytes())
        archive = json.loads(reader.SURVEY.read_bytes())["archive"]
        cls.gram, cls.heads, cls.inputs = reader.circuit(archive)

    def test_receipt(self):
        self.assertTrue(matches(reader.HERE / "tomography.json", reader.report(self.native)))

    def test_cli_rejects_an_ambiguous_or_mistyped_certificate(self):
        # Isolate the CLI's comparison of the computed result with the deposit.
        with (
            TemporaryDirectory() as folder,
            patch.object(reader, "HERE", Path(folder)),
            patch.object(sys, "argv", ["tomography"]),
            patch.object(reader, "report", return_value={"passed": True}),
        ):
            (Path(folder) / "native.json").write_text("{}", encoding="utf-8")
            receipt = Path(folder) / "tomography.json"
            receipt.write_text('{"passed": 1}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Tomography deposit differs"):
                reader.main()
            receipt.write_text('{"passed": false, "passed": true}', encoding="utf-8")
            with self.assertRaises(DuplicateKeyError):
                reader.main()

    def test_changed_last_appointment_rejects_prediction(self):
        observed = reader.time_series(self.native["signed"], len(self.heads))
        observed[-1, 0, 3] += 1
        with self.assertRaisesRegex(ValueError, "Held boundary record differs"):
            reader.inverse_spectrum(observed, self.gram, self.heads, self.inputs)

    def test_nonuniform_gains(self):
        gains = np.arange(1, len(self.gram) + 1, dtype=object)
        weighted = np.diag(gains) @ self.gram
        moments = []
        launched = self.inputs
        for _ in range(8):
            moments.append(self.heads @ launched)
            launched = weighted @ launched
        self.assertEqual(recover(self.gram, self.heads, self.inputs, moments),
                         [str(x) for x in gains])

    def test_reject_ambiguous_silent_launches(self):
        silent = [self.heads @ self.inputs] + [np.zeros((5, 5), dtype=object)] * 7
        self.assertFalse((self.gram @ self.inputs)[13].any())
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            recover(self.gram, self.heads, self.inputs, silent)
