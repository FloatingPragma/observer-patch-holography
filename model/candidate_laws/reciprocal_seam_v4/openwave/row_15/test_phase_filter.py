"""Check fixed readers, the parked guide and programmable phase controls."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import eigvalsh

from ...runner import check
from . import phase_filter as m

RESULT = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
SOURCE = json.loads(Path(m.intact.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), RESULT)
    assert min(RESULT["four_stop_sigma"]) > 1e-5
    assert (0.026 + 1e-9) * 1e-9 < 4e-11
    assert 8 * m.AMP**2 + 1e-8 == pytest.approx(99e-8, abs=1e-21)


def test_fixed_reader():
    f, d = m.blocks(SOURCE)
    b = np.column_stack(d[:3]) / m.SCALE
    tail = np.linalg.qr(b, mode="complete")[0][:, 18:]
    np.testing.assert_allclose(tail.conj().T @ b, 0, atol=1e-16)
    projected = [tail.conj().T @ v / m.SCALE for v in f[:3]]
    for y in projected:
        assert np.linalg.eigvalsh(y.conj().T @ y)[0] > 3.6e-9
    # The fourth difference has no null direction in the surviving space.
    assert np.linalg.svd(tail.conj().T @ d[3] / m.SCALE, compute_uv=False)[-1] > 1e-5
    broken = np.column_stack(d[:3] + [d[0]])
    with pytest.raises(ValueError):
        m.certify(broken, [10**12] * 24)

    r = projected[0][:, 0].copy()
    r /= np.linalg.norm(r)
    a = np.exp(1j * m.STOPS[:3] / 9) * [np.vdot(r, y[:, 0]) for y in projected]
    plus = RESULT["first_three"]["plus"]
    np.testing.assert_allclose(m.ports(a), plus, atol=1e-14, rtol=0)
    assert min(abs(a)) > 0.00047
    prices = -np.angle(a[1:] / a[:-1])
    assert abs(np.diff(prices)[0]) > 0.36
    assert 4 * np.arcsin(2 * np.sqrt(2) * 1e-5 / 0.00047) < 0.25


def test_age_blind_reading():
    # Independently compress the weights and recover the optimum posterior
    # over single-outcome vectors, with no absolute phase convention.
    f, d = m.blocks(SOURCE)
    assert len(RESULT["unknown_age"]["class_pairs"]) == 6
    assert 10100 * (0.026 + 1e-10) * 1e-10 < 5e-8
    b = np.column_stack(d[:3])
    tail = np.linalg.qr(b, mode="complete")[0][:, 18:]
    weights = []
    for k in (0, 3):
        a = [tail.conj().T @ v[:, k : k + 3] / m.SCALE for v in f[:3]]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            # No two rays coincide, even with different minority vectors.
            u, v = (np.linalg.qr(a[t])[0] for t in (i, j))
            assert np.linalg.norm(u.conj().T @ v, 2) < 0.987
        weights.append(sum(y @ y.conj().T for y in a))
    n, p = weights
    low, high = eigvalsh(n, n + p)[[0, -1]]
    assert 0.20 < low < 0.21 and 0.96 < high < 0.97
    # One known stop still permits an N-only result.
    r = np.linalg.qr(tail.conj().T @ f[0][:, 3:], mode="complete")[0][:, -1]
    row = (tail @ r).conj() @ f[0] / m.SCALE
    assert np.linalg.norm(row[:3]) > 6e-5 and np.linalg.norm(row[3:]) < 1e-14


def test_reference_and_arbitrary_control():
    # All 24 patterns have the same active phase on a held central contact.
    (w, _, _, cuts), _, _ = m.intact.e.m.sector(12)
    floor = (cuts[:, 5] == 0) & (w[:, 5:7] == 1).all(1) & ((cuts**2).sum(1) == 12)
    assert floor.sum() == 24 and (w[floor, :5] == 1).sum(1).tolist() == [2] * 24
    swaps, _ = m.intact.e.projection()
    s = m.intact.signal()
    np.testing.assert_allclose(swaps[2] @ s, s, atol=1e-14, rtol=0)
    f, d = m.blocks(SOURCE)
    z = np.column_stack([v[:, 0] for v in f + d]) / m.SCALE
    p = np.random.default_rng(907).uniform(-np.pi, np.pi, 8)
    r = m.unit_reader(z, p)
    assert abs(np.linalg.norm(r) - 1) < 1e-13
    np.testing.assert_allclose(r.conj() @ z[:, 8:], 0, atol=1e-15)
    actual = np.exp(1j * m.STOPS / 9) * (r.conj() @ z[:, :8])
    np.testing.assert_allclose(actual, m.AMP * np.exp(1j * p), atol=1e-15, rtol=0)
