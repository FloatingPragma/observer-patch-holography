"""Joint answers on the idle pair and an independent angular multiplicity check."""

import json
from itertools import product

import numpy as np

from ...dynamics import Sector
from . import mark_dark as dark


def test_two_visit_odd_effect():
    s = Sector([(0, 1), (2, 3), (1, 2)], {0: 3, 1: 2, 2: 1, 3: 1}, [0] * 3)
    hits = []
    for marked in (1, 2):
        v = np.zeros(len(s.words), complex)
        for end, z in [(0, 1), (3, 1j)]:
            w = [1] * 4
            w[marked] = 2
            w[end] = 3
            v[s.words.index(tuple(w))] = z / np.sqrt(2)
        hits.append(s.evolve(2, v)[s.words.index((1, 3, 2, 1))])
    np.testing.assert_allclose(
        np.outer(hits, np.conj(hits)),
        np.array([[1, -1], [-1, 1]]) / 16,
        atol=1e-14,
        rtol=0,
    )


def test_registered_pair_and_matched_doses():
    rows = json.loads(dark.OUT.read_bytes())["runs"]
    wide, narrow = [r for r in rows if r["sweeps"] == 10240]
    gain = wide["occupied_slope"] / narrow["occupied_slope"]
    weights = np.array([0.05, 0.05, 0.1, 0.2, 0.25, 0.35])
    for t in (0.001, 1.0, 6.0):
        z = t * weights * wide["occupied_slope"]
        y = t * weights * gain * narrow["occupied_slope"]
        np.testing.assert_allclose(z / (1 + z), y / (1 + y), rtol=3e-14)
    for r, scale in [(wide, 1.0), (narrow, gain)]:
        x = dark.packet(r["sweeps"], r["width"]) * np.sqrt(scale)
        coincidence = (
            sum(np.linalg.norm(a[:, 1:-1:2] - a[:, 2::2]) ** 2 for a in (x, x.T)) / 64
        )
        np.testing.assert_allclose(
            64 * r["sweeps"] * coincidence, r["contact"] * scale, rtol=5e-11
        )
    assert 1.98 < gain * narrow["contact"] / wide["contact"] < 2
    assert 1.99 < gain * narrow["signs"] / wide["signs"] < 2


def count_law(w, dose):
    p = dose * w / (1 + dose * w)
    counts = np.zeros(len(w) + 1)
    singles = np.zeros_like(w)
    for bits in product((0, 1), repeat=len(w)):
        z = np.where(bits, p, 1 - p).prod()
        counts[sum(bits)] += z
        if sum(bits) == 1:
            singles[bits.index(1)] += z
    p0, p1, p2 = counts[:3]
    return singles / p1, 1 - 2 * p2 * p0 / p1**2


def test_counts_and_held_change():
    def menu(t, c):
        d = 0.4 + c * t
        return np.tile([(1 + d) / 8, (1 - d) / 8], 4)

    for c in (-0.6, 0, 0.6):
        for t in (0.03, 0.2):
            w = menu(t, c)
            for dose in (0.0007, t, 2.5):
                recovered, purity = count_law(w, dose)
                np.testing.assert_allclose(recovered, w, rtol=2e-14)
                np.testing.assert_allclose(purity, w @ w, rtol=2e-14)

        def log_count(t):
            return -np.log(count_law(menu(t, c), 0.5)[1])

        dt = 1e-5
        slope = (log_count(dt) - log_count(-dt)) / (2 * dt)
        np.testing.assert_allclose(slope, -0.8 * c / 1.16, atol=4e-10, rtol=0)


def test_saturation_order():
    w = np.array([0.01, 0.04, 0.1, 0.15, 0.3, 0.4])
    for coefficient in (0.0, 0.023, 0.145):
        old = np.sort(w)[::-1].cumsum()
        for t in (0.01, 1, 2, 20):
            new = w / (1 + t * coefficient * w)
            new = np.sort(new / new.sum())[::-1].cumsum()
            assert np.all(new <= old + 2e-14)
            if coefficient:
                assert new[0] < old[0]
            old = new
