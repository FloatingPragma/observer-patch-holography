"""Recover the same inter-visit branches by three different criteria."""

import json
from pathlib import Path

import numpy as np

from . import count_energy as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def signal(rates):
    z = 2 * np.array(rates) / DATA["unit"] - 1
    assert np.max(abs(z.real)) <= 1
    return z[:, 0] + 1j * z[:, 1]


def calibrated(side):
    panel = DATA[side]
    z = signal(panel["sweep"])
    q = (-np.angle(z)) % (2 * np.pi)
    assert len(q) == 120 and np.min(np.diff(q)) > 0.00068
    assert np.min(abs(z)) > 0.9999999
    w = np.array(panel["history"]) / DATA["unit"]
    n = w.argmax(axis=1)
    assert np.bincount(n).tolist() == [85, 35]
    energy = q + 2 * np.pi * n
    assert 1.48538 < min(energy) < 1.48539 and 8.48465 < max(energy) < 8.48466
    value = signal(panel["adjacent"])
    # The mean phase of adjacent counts is also a moment of the four ports.
    np.testing.assert_allclose(
        value,
        (w @ np.exp(-0.5j * np.pi * c.T)) * np.exp(-1j * q / 4),
        rtol=0,
        atol=1e-7,
    )
    assert np.max(abs(energy - np.array(panel["duration"]) / DATA["unit"])) < 0.667
    reindexed = w[np.arange(len(n))[:, None], (c.T[None, :] + n[:, None]) % 4]
    assert (reindexed[:, 0] - reindexed[:, 1:].max(1)).min() > 0.1163
    adjacent = value * np.exp(1j * energy / 4)
    assert min(adjacent.real - abs(adjacent.imag)) > 0.1926
    assert max(abs(np.angle(adjacent))) < 0.3332
    return energy, reindexed, adjacent


def test_all_pairs():
    c.verify(c.read(), DATA)
    e, u, a = calibrated("left")
    h, v, b = calibrated("right")
    # Average over relative clock origins. The strengths convolve modulo four.
    d = np.array(
        [
            sum(u[:, k, None] * v[None, :, (j - k) % 4] for k in range(4))
            for j in range(4)
        ]
    )
    diff = np.min(d[0] - d[1:].max(0))
    assert diff > 0.01048
    assert abs(diff - DATA["paired"]["independent_gap"] / DATA["unit"]) < 1e-7
    z = a[:, None] * b
    assert np.min(z.real - abs(z.imag)) > 0.0202
    assert np.min(e) + np.min(h) > 2.97076 and np.max(e) + np.max(h) < 16.97
    i, j = DATA["paired"]["example"]
    table = np.array(DATA["paired"]["four_origins"]) / DATA["unit"]
    np.testing.assert_allclose(table.mean(0), d[:, i, j], rtol=0, atol=3e-8)
    assert table[0, 1] > 0.81 and table[3, 0] > 0.71
    assert DATA["paired"]["locked_winners"][0] == 4827
    # No interference when the number of visits is recorded separately.
    np.testing.assert_allclose(
        np.sum(abs(c.PORTS / 4) ** 2, axis=1), 0.25, rtol=0, atol=1e-14
    )


def test_unfolded_generator_and_means():
    # Independent active price calibration without any harmonic port data.
    halves = []
    for left in (True, False):
        u, h, i, _ = c.f.half(left)
        z, v = np.linalg.eig(u)
        phi = (-np.angle(z)) % (2 * np.pi)
        rates = (v.conj().T @ h @ v).diagonal().real
        k = phi + 2 * np.pi * np.rint((rates - phi) / (2 * np.pi))
        np.testing.assert_allclose(
            (v * np.exp(-1j * k)) @ v.conj().T, u, atol=1e-10, rtol=0
        )
        halves.append((v[i] * k) @ v[i].conj().T)
    m, _ = c.b.source(False)
    y = m @ c.b.PAIR.T
    cost = np.kron(halves[0], np.eye(4)) + np.kron(np.eye(4), halves[1])
    means = np.sum(y.conj() * (cost @ y), axis=0).real / np.sum(abs(y) ** 2, axis=0)
    np.testing.assert_allclose(
        means, np.array(DATA["pair_mean"]) / DATA["unit"], atol=1e-8, rtol=0
    )
    assert means[1] - means[0] > 0.8537


def test_relative_origin_bias():
    """Move probability from the most favourable to the least favourable origin."""
    left = c.half(True)[1]
    right = c.half(False)[1]
    tables = np.stack([c.both(left, right, j) for j in c.T])
    locked = tables[0, 0] - tables[0, 1:].max(axis=0)
    assert (locked > 2e-6).sum() == 4825
    assert (locked >= -2e-6).sum() == 4827
    gaps = tables[:, :1] - tables[:, 1:]
    assert gaps.shape == (4, 3, 120, 120)
    mean = gaps.mean(axis=0)
    span = np.ptp(gaps, axis=0)
    # Each of the 43,200 linear contrasts can lose at most TV times its span.
    assert (mean - 0.00755 * span).min() > 7.5e-7
    ratios = np.divide(mean, span, out=np.full_like(mean, np.inf), where=span > 0)
    assert np.unravel_index(ratios.argmin(), ratios.shape) == (0, 37, 37)
    assert 0.00755054 < ratios.min() < 0.00755055
    assert DATA["paired"]["example"] == [37, 37]
    # The deposited four rows independently witness this nearby reversal.
    rates = np.array(DATA["paired"]["four_origins"], dtype=np.int64)
    gap = rates[:, 0] - rates[:, 1]
    assert (gap.argmin(), gap.argmax()) == (0, 3)
    assert 25000 * gap.sum() + 755 * (gap[0] - gap[3]) > 0
    assert 25000 * gap.sum() + 756 * (gap[0] - gap[3]) < 0


def test_transfer_width():
    # Use the same uncertainty bank for both joined returns, including split
    # misses. Allow a separate 0.0015 per calibrated conditional price.
    from .test_fragment_branch import shared_cap

    lo, hi = DATA["pair_mean"]
    assert (hi - lo) / DATA["unit"] - 0.003 > 0.8507
    assert shared_cap(0.47) < 0.8500
