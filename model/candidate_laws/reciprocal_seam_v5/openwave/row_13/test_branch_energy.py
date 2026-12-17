"""The transfer test sees an invisible phase on both sharp launches."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import branch_energy as b


def test_transfer():
    receipt = json.loads(b.OUT.read_text())
    actual = b.report()
    sharp = receipt["sharp_strict"]
    for key in ("free", "flip", "sharp_strict"):
        for got, want in zip(actual.pop(key), receipt[key], strict=True):
            np.testing.assert_allclose(got, want, atol=3, rtol=0)
    assert actual == {k: receipt[k] for k in actual}
    # A price conserved on the branch must also pass the sharp N trial.
    _, left, start, right, end = receipt["free"]
    assert start[0] == 0
    for sign in (-1, 1):
        candidate = (left[0] - right[0] + sign * 2e-5 * b.UNIT) / (
            end[0] - sign * 1e-5 * b.UNIT
        )
        assert abs(candidate - 0.05305165) < 0.00060
    for free, flip in zip(receipt["free"], receipt["flip"], strict=True):
        assert free[:2] == flip[:2]
    for arm, target, bound in (("free", 0, 0.00245), ("flip", 1, 0.0044)):
        change, c, error = b.residual(receipt[arm], sharp, 1e-5)
        assert 0.01458 < c < 0.01459
        assert np.linalg.norm(change - np.fliplr(np.eye(2)) * target, 2) + error < bound

    # Independently use the local Hamiltonian to check both quadratures
    # when the wrong electric sign is transferred from the separate pair.
    odd = np.array([[1, -1], [-1, 1]]) / 2
    high = np.diag([0, 1])
    h = np.pi / 2 * odd + high / 12
    turn = expm(-1j * h)
    price = odd - high / (6 * np.pi)
    wrong, _, err = b.residual(receipt["free"], [sharp[0], b.UNIT - sharp[1]], 1e-5)
    np.testing.assert_allclose(
        wrong, turn.conj().T @ price @ turn - price, atol=1e-7, rtol=0
    )
    assert np.linalg.norm(wrong, 2) - err > 0.072


def test_material_label_record_destroys_inversion():
    receipt = json.loads(b.OUT.read_text())
    data = receipt["free"]
    for row in data[1:]:
        row[2:] = [sum(row[:2]) / 2] * 4
    with pytest.raises(AssertionError):
        b.residual(data, receipt["sharp_strict"], 1e-5)


def test_phase_before_a_conserving_turn():
    receipt = json.loads(b.OUT.read_text())
    change, _, error = b.residual(receipt["free"], receipt["sharp_strict"], 1e-5)
    measured = np.linalg.norm(change, 2) + error
    odd = np.array([[1, -1], [-1, 1]]) / 2
    high = np.diag([0, 1])
    k = odd + high / (6 * np.pi)
    for drift, limit in ((0, 0.00491), (0.0001, 0.00511)):
        assert 2 * np.arcsin(measured + drift) < limit
        physical = k + drift * high
        for phi in (limit, -0.7, np.pi, 2 * np.pi):
            t = expm(-1.73j * physical) @ np.diag([1, np.exp(1j * phi)])
            exact = np.linalg.norm(t.conj().T @ physical @ t - physical, 2)
            proxy = np.linalg.norm(t.conj().T @ k @ t - k, 2)
            assert abs(exact - abs(np.sin(phi / 2))) < 1e-13
            assert abs(proxy - exact) < drift + 1e-13
