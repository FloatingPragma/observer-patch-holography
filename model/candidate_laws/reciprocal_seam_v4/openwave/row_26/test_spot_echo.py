"""Full exchange, independent RAMSEY launch contrasts and a detector that can fail."""

from itertools import product
import json

import numpy as np
import pytest
from sympy import Matrix

from . import spot_echo as e


def test_basis_and_calibration():
    assert Matrix(e.DESIGN.astype(int).tolist()).det() == 41472
    m = e.m
    x = m.CENTRE
    f = m.feature(x)
    raw = f @ m.settings()
    d = np.column_stack((np.zeros(3), np.eye(3), 2 * x)) @ m.settings()
    proj = np.eye(5) - np.outer(raw, raw.conj()) / np.vdot(raw, raw)
    target = 4 * (d.conj() @ proj @ d.T).real / np.vdot(raw, raw).real
    gains, launches = e.launches(e.c.SETTINGS)
    xport, yport = e.pilot(launches)
    measured = (2 * xport - 1) ** 2 + (2 * yport - 1) ** 2
    result = e.geometry(gains, measured)
    np.testing.assert_allclose(target, result["metric"], atol=1e-8, rtol=0)
    assert np.linalg.eigvalsh(target).min() > 0.99
    assert result["scalar"] == pytest.approx(2.009839, abs=2e-6)


@pytest.mark.parametrize("tag", [4, 5])
def test_all_measured_pairs_and_held_launch(tag):
    points = np.vstack((e.c.SETTINGS, e.c.HELD))
    all_gains, launches = e.launches(points)
    gains = all_gains[:14]
    training = e.DESIGN
    held = np.array([e.c.basis(x) for x in e.c.HELD])
    xport, yport = e.pilot(launches)
    ideal = (2 * xport - 1) ** 2 + (2 * yport - 1) ** 2
    full, loss = e.terminal(tag, points)
    for dial, table in zip(e.DIALS, full, strict=True):
        p = 2 * dial - 1 / 3
        np.testing.assert_allclose(
            table, ideal * ((1 - p) ** 2 / 6 + p * p / 3), atol=2e-13, rtol=0
        )
        gram = e.recover(gains, table[:14, :14])
        predict = training @ gram @ held.T / np.outer(gains, all_gains[14:])
        np.testing.assert_allclose(predict, ideal[:14, 14:], rtol=0, atol=1e-11)
        assert e.geometry(gains, table[:14, :14])["scalar"] == pytest.approx(
            2.009839, abs=2e-6
        )
    assert max(abs(full[0] - full[-1]).ravel()) < 2e-14
    assert min(abs(loss[:, 0, 0] - full[:, 0, 0])) > 0.08
    assert abs(loss[-1, 0, 0] - loss[0, 0, 0]) > 0.00006
    assert (loss[-1, 0, 0] > loss[0, 0, 0]) == (tag == 5)


def test_two_trial_exchange_and_receipt():
    # Independent finite identity. Both plus and minus outcomes are retained.
    _, arms = e.launches(e.c.SETTINGS)
    for x, y in product(arms[:3], repeat=2):
        a = np.kron(x, y)
        b = np.kron(y, x)
        plus, minus = [np.linalg.norm((a + sign * b) / 2) ** 2 for sign in (1, -1)]
        assert plus + minus == pytest.approx(1)
        assert plus - minus == pytest.approx(abs(np.vdot(x, y)) ** 2)
    saved = json.loads(e.OUT.read_bytes())
    new = e.report()
    assert saved["manifest_sha256"] == new["manifest_sha256"]
    for panel, expected in zip(new["rows"], saved["rows"], strict=True):
        assert panel["central_loss_slope"] == pytest.approx(
            expected["central_loss_slope"], abs=1e-11
        )
        for record, target in zip(panel["records"], expected["records"], strict=True):
            for name in ("terminal", "pinched", "scalar", "metric"):
                np.testing.assert_allclose(
                    record[name], target[name], atol=2e-6, rtol=0
                )
