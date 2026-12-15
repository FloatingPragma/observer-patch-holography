"""All paired answers and a full tensor replay in the past cone."""

from fractions import Fraction
import json

import numpy as np

from ...dynamics import RATE
from . import fair_markers as f


def launch_rows():
    # Amplitudes of a 2 after A at 11,12,13, as rows on the launch subspace.
    a, b = (1 - 1j) / 2, (1 + 1j) / 2
    c11 = np.array([0, b, a, 0, 0])
    c12 = np.array([0, 0, 0, a, b])
    c13 = np.array([0, 0, 0, b, a])
    return c13, (1j * c11 + c12) / 2


def test_all_contacts_and_coherences():
    unit = np.eye(5)
    u, v = launch_rows()
    first = np.outer(u.conj(), u)
    late = np.outer(v.conj(), v)
    assert np.array_equal(first @ late, 0 * unit)
    assert np.array_equal(first @ first, first)
    assert np.array_equal(late @ late, late / 2)
    for d in f.s.DISTANCES:
        for pair, target in zip(
            f.LOTTERY, (unit - first - late, late, first, 0 * unit), strict=True
        ):
            p = f.replay(d, pair)
            assert np.array_equal(p.sum(axis=0), unit)
            assert np.array_equal(4**d * p[3], target)
        a = 2.0 ** (-1 - d)
        p = f.pooled(d)
        assert np.array_equal(p[2] + p[3], a * unit)
        assert np.array_equal(p[3], a * a * unit)
        assert np.array_equal(f.pooled(d, remove=False)[3], (a * a + a / 4) * unit)
        omitted = ((1, 0), (2, 0))
        assert not f.pooled(d, omitted)[3].any()
        assert np.array_equal(f.pooled(d, omitted, remove=False)[3], a * unit / 4)


def test_limits_and_retained_misses():
    # Two occupied taps are outside the five-dimensional source code.
    for d in f.s.DISTANCES:
        extra = ((12, 13),)
        assert f.replay(d, (2, 2), code=extra)[3, 0, 0] * 4**d == 0.25
        assert f.pooled(d, code=extra)[3, 0, 0] * 4**d == 0.25
        assert f.pooled(d, f.LOTTERY[:3], code=extra)[3, 0, 0] * 4**d == 0.25
    # For the accepted branch the first marker is replaced at 14 before count 3.
    assert not f.pooled(1, require_two=True)[3].any()
    assert abs(launch_rows()[0] @ np.r_[1, f.s.ARMS["D"]]) ** 2 / 8 == 1 / 32
    trials = json.loads(f.OUT.read_text())
    second_only = trials["trials"][1]["fair_outcomes_00_01_10_11"]
    assert second_only["D"][1] == 61 / 512
    assert second_only["D_aligned"][1] == 67 / 512


def dense(d, pair, gates=None):
    """Keep every qutrit basis word in the backward cone [10, 15+2d]."""
    width = 6 + 2 * d
    endpoint = 3 + d
    wave = np.zeros((3,) * width + (5,), complex)
    for i, word in enumerate(f.CODE):
        indices = [0] * width
        for tap in word:
            indices[tap - 10] = 1
        wave[(*indices, i)] = 1
    phase = np.exp(-2j * RATE)
    for count in range(1, 4 + d):
        for left in range((count - 1) % 2, width - 1, 2):
            wave = (
                (1 + phase) * wave + (1 - phase) * wave.swapaxes(left, left + 1)
            ) / 2
        if count in (1, 3):
            idx = list(range(3))
            k = pair[count // 2] - 1
            idx[k], idx[2] = idx[2], idx[k]
            if gates is None:
                wave = np.take(wave, idx, axis=3)
            else:
                rotated = np.tensordot(gates[count // 2], wave, axes=([1], [3]))
                wave = np.moveaxis(rotated, 0, 3)
        if count == 1 + d:
            # Select 3 and return 1 to the receiver.
            wave = np.take(wave, [2, 1, 0], axis=endpoint)
            wave.swapaxes(0, endpoint)[1:] = 0
    result = np.take(wave, 2, axis=endpoint).reshape(-1, 5)
    return result.conj().T @ result


def test_independent_full_tensor():
    for d in (1, 2):
        for pair in f.LOTTERY:
            np.testing.assert_allclose(
                dense(d, pair), f.replay(d, pair)[3], rtol=0, atol=2e-14
            )


def test_general_unitary_bound():
    u, v = launch_rows()
    code = np.array([np.eye(5)[0], u.conj(), np.sqrt(2) * v.conj()]).T
    z = np.exp(2j * np.pi / 3)
    fourier = z ** np.outer(np.arange(3), np.arange(3)) / np.sqrt(3)
    gates = (fourier @ np.diag([1, 1j, 1]), fourier.conj())
    a, b = gates[0][2, :2]
    c, e = gates[1][2, :2]
    row = np.array([a * c, b * c, a * e / np.sqrt(2)])
    target = np.outer(row.conj(), row) + np.diag([0, 0, abs(a * c) ** 2 / 2])
    for d in (1, 2):
        gram = 4**d * code.conj().T @ dense(d, (1, 1), gates) @ code
        np.testing.assert_allclose(gram, target, rtol=0, atol=2e-14)


def test_receipt():
    record = json.loads(f.OUT.read_text())
    current = f.receipt()
    for d, (row, stored) in enumerate(
        zip(current["trials"], record["trials"], strict=True), start=1
    ):
        assert Fraction(row["fair_blank_joint"]) == Fraction(1, 4 * 4**d)
        assert Fraction(row["three_pair_blank_joint"]) == Fraction(1, 3 * 4**d)
        key = "fair_outcomes_00_01_10_11"
        a, b = row.pop(key), stored.pop(key)
        for profile in f.s.ARMS:
            np.testing.assert_allclose(a[profile], b[profile], rtol=0, atol=1e-12)
    assert record == current
