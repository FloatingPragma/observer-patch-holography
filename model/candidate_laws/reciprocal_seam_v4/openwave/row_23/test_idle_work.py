"""Check one circulation, the switch bill and the full-sector mixing criterion."""

from itertools import combinations, product
import json
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import idle_work as meter


def test_terminal_records_and_unseen_cost():
    receipt = json.loads(meter.OUT.read_text())
    replay = meter.report()
    assert replay["pulse_circuit"] == receipt["pulse_circuit"]
    assert replay["manifest_sha256"] == receipt["manifest_sha256"]
    t = receipt["first_flip"]
    assert replay["first_flip"] == pytest.approx(t, abs=1e-12)
    for i, (row, stored) in enumerate(
        zip(replay["rows"], receipt["rows"], strict=True)
    ):
        for key in ("end_after_three", "odd_after_two"):
            np.testing.assert_allclose(row[key], stored[key], atol=2e-12, rtol=0)
        rates = stored["end_after_three"]
        odds = np.array(stored["odd_after_two"])
        if i == 2:
            assert np.ptp(rates) < 1e-12 and np.ptp(odds) < 1e-12
            with pytest.raises(ValueError, match="no resolved"):
                meter.estimate(rates, t)
            continue
        predicted = meter.estimate(rates[:4], t)
        assert predicted["chi"] == pytest.approx(1 / 108, abs=1e-12)
        assert predicted["g"] == pytest.approx(pi / 4, abs=1e-12)
        for key, data in (
            ("hits", rates),
            ("switch_change", pi / 2 * (odds - odds[1])),
        ):
            for calc in (predicted, stored["prediction"]):
                np.testing.assert_allclose(calc[key], data, atol=3e-12, rtol=0)
        assert predicted["switch_change"][0] > 0.19
        assert predicted["switch_change"][2] < -0.10
    planted = replay["extra_circulation_end_at_three"]
    assert planted == pytest.approx(
        receipt["extra_circulation_end_at_three"], abs=1e-12
    )
    assert abs(receipt["rows"][0]["prediction"]["hits"][-1] - planted) > 0.034


def test_resolution_and_gain():
    receipt = json.loads(meter.OUT.read_text())
    for row in receipt["rows"][:2]:
        rates = np.array(row["end_after_three"][:4])
        t = receipt["first_flip"]
        reference = meter.estimate(rates, t)
        offset = meter.estimate(0.2 + 0.4 * rates, t)
        assert offset["chi"] == pytest.approx(reference["chi"], abs=1e-12)
        assert abs(offset["switch_change"][-1] - reference["switch_change"][-1]) > 0.03
        # Check corners independently of the analytic propagation bound.
        for signs in product((-1, 1), repeat=5):
            delta = 1e-6 * np.array(signs)
            noisy = meter.estimate(rates + delta[:4], t + delta[4])
            assert abs(noisy["chi"] - reference["chi"]) * 54 < 0.00017
            for key, tol in (("hits", 0.0012), ("switch_change", 0.006)):
                np.testing.assert_allclose(noisy[key], reference[key], atol=tol, rtol=0)


def test_waiting_control_all_inputs():
    s, pairs, idx, _ = meter.setup()
    ha, hb = [s._generator(layer) for layer in s.layers]
    a = expm(-1j * ha)
    end = np.array([i == 0 for i, _ in pairs])
    source = np.diag(end.astype(float))
    swap = np.eye(len(end))[s.swaps[idx]]
    cut = np.array(s.fluxes)[:, idx]
    for j in (-1, 1, 3):
        delta = np.diag(((cut + 9 * j) ** 2 - cut**2) / 108)
        fired = expm(-1j * (hb + delta))
        mask = np.diag(np.exp(0.5j * j * end))
        scalar = (
            np.exp(-1j * delta.diagonal().max())
            if j > 0
            else np.exp(-1j * delta.diagonal().min())
        )
        np.testing.assert_allclose(fired, scalar * mask @ expm(-1j * hb), atol=1e-12)
        for item in (hb, delta, source):
            np.testing.assert_allclose(fired.conj().T @ item @ fired, item, atol=1e-12)
        total = mask.conj().T @ ha @ mask - ha
        local = -pi / 4 * (mask.conj().T @ swap @ mask - swap)
        np.testing.assert_allclose(total, local, atol=1e-12)
    # Independent effect-level reconstruction on every input at B's exit.
    pulled = a.conj().T @ source @ a
    t = np.sum(abs(a[~end, pairs.index((0, 10))]) ** 2)
    y = t / (6 * pi)
    coeff = y - 1j * np.sqrt(t * (1 - t) - y * y)
    np.testing.assert_allclose(
        (~end)[:, None] * pulled * end, coeff * (~end)[:, None] * swap * end, atol=1e-12
    )


def test_prefix_isolation_and_stays():
    s, pairs, _, _ = meter.setup()
    assert set(pairs) == set(combinations(range(12), 2))
    n = np.array([[k in row for row in pairs] for k in range(12)], dtype=float)
    a, b = [expm(-1j * s._generator(layer)) for layer in s.layers]
    f = b @ a
    # Recover each successive binary occupancy by a single compression.
    p = np.sum(abs(a[n[0] == 0, pairs.index((0, 10))]) ** 2)
    assert 0.49 < p < 0.50
    for k in range(11):
        z = f if k % 2 == 0 else f.conj().T
        x = n[: k + 1].sum(axis=0)
        change = z.conj().T @ (x[:, None] * z) - np.diag(x)
        dephased = np.where(n[k, :, None] == n[k], change, 0)
        np.testing.assert_allclose(dephased, np.diag(p * (n[k + 1] - n[k])), atol=2e-12)
    for j in range(len(pairs)):
        assert abs(f[j, j]) > 0.2
        for perm in s.swaps:
            assert abs(f[perm[j], j]) > 0.2
