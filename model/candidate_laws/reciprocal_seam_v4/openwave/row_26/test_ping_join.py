"""Explicit records, a retained-word control and bounds on both contrasts."""

from itertools import product
import json

import numpy as np

from . import ping_join as experiment


def test_one_terminal_prediction():
    report = experiment.report()
    saved = json.loads(experiment.OUT.read_bytes())
    assert saved["manifest"] == report["manifest"]
    for panel, old in zip(report["panels"], saved["panels"], strict=True):
        assert panel["sites"] == old["sites"] == [1370901768, 1370899716, 1370899719]
        p = panel["hop"]
        assert 0.4996 < p < 0.5 and abs(old["hop"] - p) < 1e-12
        live, saved_pair = panel["collision"], old["collision"]
        assert live.keys() == saved_pair.keys()
        for key in ("blank_gain", "speed"):
            np.testing.assert_allclose(live[key], saved_pair[key], atol=1e-12, rtol=0)
        for check, prior in zip(live["checks"], saved_pair["checks"], strict=True):
            assert check.keys() == prior.keys()
            for key in check:
                np.testing.assert_allclose(check[key], prior[key], atol=1e-12, rtol=0)
        _, (a, b) = experiment.source.guide(panel["field"])
        f = b @ a
        plus, minus = experiment.source.launches(f)
        blank = np.array(panel["rows"][3]["joint"])
        for row, prior in zip(panel["rows"], old["rows"], strict=True):
            for key in row:
                np.testing.assert_allclose(row[key], prior[key], atol=1e-12, rtol=0)
            t = row["t"]
            rho = ((1 + t) * plus + (1 - t) * minus) / 2
            joint, _, full = experiment.trial(f, rho)
            np.testing.assert_allclose(full, np.eye(3) / 3, atol=1e-13, rtol=0)
            np.testing.assert_allclose(joint.sum(0), blank.sum(0), atol=1e-13, rtol=0)
            np.testing.assert_allclose(joint.sum(2), blank.sum(2), atol=1e-13, rtol=0)
            assert abs(joint[:, :, 0].sum() - 1 / 3) < 1e-13
            expected = experiment.decode(p, row["terminal"])
            np.testing.assert_allclose(expected, joint, atol=1e-13, rtol=0)
            # Separate replay of write four by all the labelled pure operations.
            direct = 0
            for sender, first, second in product(range(2), repeat=3):
                mask = np.diag((np.arange(3) == sender) == bool(first))
                far = np.diag((np.arange(3) == 2) == bool(second))
                u = f[2] @ far @ f @ mask
                direct += (u @ rho @ u.conj()).real / 2
            assert abs(direct - row["terminal"]) < 1e-13
            for dp, dy in product((-1e-5, 1e-5), repeat=2):
                shifted = experiment.decode(p + dp, row["terminal"] + dy)
                assert shifted.min() > 0.04 and shifted.max() < 0.25
                assert (
                    abs(experiment.entropy(shifted) - experiment.entropy(joint))
                    < 0.00011
                )
        receipts = panel["rows"]
        assert receipts[0]["terminal"] - receipts[-1]["terminal"] > 0.0306
        ent = np.array([r["observed_entropy"] for r in receipts])
        assert ent[2] - ent[1] > 0.00607 and ent[5] - ent[4] < -0.00605


def test_same_word_and_held_slopes():
    for panel in json.loads(experiment.OUT.read_bytes())["panels"]:
        rows = panel["rows"]
        pair = panel["collision"]
        z = pair["blank_gain"]
        assert 3.1997 < z < 3.2 and pair["speed"] > 0.0306
        tables = [np.ravel(r["joint"]) for r in rows]
        slope = (tables[-1] - tables[0]) / 2
        residuals = []
        for table, row in zip(tables, pair["checks"], strict=True):
            # Sum diagonal joint masses, and differentiate all eight labels.
            same = np.trace(np.outer(table, table))
            entropy_slope = -slope @ np.log(table)
            match_slope = 2 * slope @ table
            residuals.append(entropy_slope + z * match_slope)
            np.testing.assert_allclose(
                [same, entropy_slope, match_slope, residuals[-1]],
                [
                    row["same_word"],
                    row["entropy_slope"],
                    row["coincidence_slope"],
                    row["residual"],
                ],
                atol=1e-12,
                rtol=0,
            )
        assert abs(residuals[3]) < 1e-12 and residuals[5] < -0.00015
        _, a, b, _, c, d, _ = residuals
        assert (a - d - 3 * (b - c)) / 8 > 0.000035
