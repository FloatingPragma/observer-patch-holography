"""Audit the two-radius comparison separately from the sign predictor."""

from math import log
from unittest.mock import patch
import json

import numpy as np
import pytest

from ...unison_weave.law import Weave, TEST
from ..reading_check import check_readings
from . import larger, radii, settle
from ..seat_joint import run

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_support_and_bound():
    result = radii.report()
    assert result == json.loads((settle.HERE / "radii.json").read_bytes())
    assert len(result["panels"]) == 6
    for row in result["panels"]:
        for k, expected in zip(
            ("odd", "Q", "meter", "work"), (-1, -1 / 48, -1 / 48, -1 / 24), strict=True
        ):
            assert row[k]["outside"] < 1e-12
            assert abs(row[k]["contact"] - expected) < 1e-12
    assert result["two_radius_error_floor"] == log(2) / 3


def test_sign_probabilities_and_full_readouts():
    result = larger.report()
    check_readings(result, json.loads((settle.HERE / "larger.json").read_bytes()))
    assert len(result["prefixes"]) == 19 and result["checked"] == 7432
    assert all(not row["necessary_sign_and_size"] for row in result["prefixes"])
    prob = []
    for i, (h, t, _) in enumerate(larger.deliveries()):
        # Forecast from delivered comparisons before auditing the implementation.
        p, word = larger.predict(h, t)
        prob.append(p)
        readings = []
        read = Weave.read

        def monitor(self, ask):
            q = np.full(320, -1.0)
            for b in (0, 1):
                sites = ask & (self.basis == b)
                q[sites] = np.abs(self.word[sites] @ TEST[b].conj()) ** 2
            readings.append(q)
            return read(self, ask)

        with patch.object(Weave, "read", monitor), run.opening(("mask", i)):
            sample = run.s.law.simulate(2, run.SEED, late=True)
        assert (
            run.old.feedback.full_digest(sample)
            == json.loads((run.VIEW / "manifest.json").read_bytes())["cases"][
                f"{i:03}"
            ]["full"]
        )
        np.testing.assert_allclose(p, np.stack(readings[:21]), atol=1e-9, rtol=0)
    q = np.stack(prob)
    for a, b in [(0, 4), (3, 7)]:
        assert (q[a] >= 0).tolist() == (q[b] >= 0).tolist()
        assert (np.abs(q[a] - q[b]) > 1e-10).sum() <= 2
    # The 104 and 242 hand distributions are the same whenever active.
    for site in (104, 242):
        x = q[:, 2, site]
        assert np.ptp(x[x >= 0]) < 1e-12 and (x >= 0).sum() == 4
    assert np.flatnonzero(q[:, 2, 105] >= 0).tolist() == [1]
    assert np.flatnonzero(q[:, 2, 107] >= 0).tolist() == [6]
    assert max(t["extra_bits"] for t in result["prefixes"]) < 0.54
