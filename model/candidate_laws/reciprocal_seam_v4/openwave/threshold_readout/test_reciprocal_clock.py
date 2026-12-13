"""Direct linear response, reordered sweep and shifted reciprocity checks."""

import json
from pathlib import Path

import numpy as np

from ..row_15 import nine_meter as m

CLOCK = np.array([2, 1, 0, 3, 2, 1, 0, 1])
B = np.array([0, 1, 2, 3, 4, 5, 6, 5])
HEIGHT = np.r_[0, np.cumsum(np.sign(np.diff(CLOCK)))]
LAST = 24


def cut_time(s):
    return 2 * ((s + 3 - CLOCK) // 4) + HEIGHT - 1


def raw(x, cuts, gates, size):
    """Derivative for exp(+i ε F_j) on the unaltered native clock."""
    out = np.empty((4, size, 8, 8))
    for s in range(4):
        v = np.column_stack((x, 1j * cuts * x[:, None]))
        for t in range(size):
            v = gates[(s + t) % 4] @ v
            out[s, t] = 2 * ((v[:, 0, None].conj() * cuts).T @ v[:, 1:]).real
        x = gates[s] @ x
    return out


def check_reordering(g, x, ids):
    # Conjugate each cut's four-count factor to a symmetric gate.
    prices = np.repeat(g.d[:, :8], 5, axis=0)[ids]
    y = np.exp(1j * (prices @ (1.5 - CLOCK))) * x
    gates = []
    for i in range(8):
        d = np.exp(-1.5j * prices[:, i])
        gate = g.gate(i)[ids][:, ids]
        assert np.linalg.norm((gate - gate.T).data) < 1e-12
        gates.append((d, gate))

    def apply(x, i):
        d, gate = gates[i]
        return d * (gate @ (d * x))

    # First common layer has label 0. Apply the visits with negative labels.
    for h in range(min(HEIGHT), 0):
        for i in np.flatnonzero((HEIGHT <= h) & ((HEIGHT - h) % 2 == 0)):
            y = apply(y, i)
    result = y.copy()
    for i in range(0, 8, 2):
        result = apply(result, i)
    phase = np.vdot(y.conj(), result)
    assert np.linalg.norm(result - phase * y.conj()) < 1e-10


def check_kernel(k):
    by_lag = {}
    for s in range(4):
        for i in range(8):
            for j in range(8):
                delta = B[i] - B[j]
                d = abs(i - j)
                first = 1 + (CLOCK[j] - s) % 4 + 2 * d + delta
                assert first <= LAST and abs(k[s, first - 1, i, j]) > 0.009
                for n in range(1, LAST + 1):
                    val = k[s, n - 1, i, j]
                    lag = cut_time(s + n)[i] - cut_time(s)[j]
                    assert lag == d + 2 + 2 * ((n - first) // 4)
                    if n < first:
                        assert abs(val) < 1e-11
                    signature = (min(i, j), max(i, j), lag)
                    assert abs(val - by_lag.setdefault(signature, val)) < 1e-11
                    rev = n - 2 * delta
                    if 1 <= rev <= LAST:
                        start = (s + CLOCK[i] - CLOCK[j]) % 4
                        assert abs(val - k[start, rev - 1, j, i]) < 1e-11
    avg = k.mean(axis=0)
    for i in range(7):
        a, b = (i, i + 1) if B[i + 1] > B[i] else (i + 1, i)
        assert avg[3, a, b] > 0.1
        assert abs(avg[3, a, b] - 3 * avg[3, b, a]) < 1e-11
    for t in range(1, LAST - max(B) + 1):
        i, j = np.indices((8, 8))
        n = t + B[i] - B[j]
        shifted = np.where(n > 0, avg[n - 1, i, j], 0.0)
        np.testing.assert_allclose(shifted, shifted.T, atol=1e-11, rtol=0)


def test_two_clocks():
    doc = json.loads(Path(__file__).with_name("nine_scale.json").read_text())
    g = m.guide(False)
    assert all(CLOCK[i] == s for s, layer in enumerate(m.LAYERS) for i in layer)
    assert np.array_equal(np.diff(CLOCK) % 4 - 2, np.diff(B))
    for name, companion in (("N", 4), ("P", 5)):
        ids = np.repeat(g.data[0][:, 9] == companion, 5)
        x = m.bank(companion)[0][ids]
        cuts = np.repeat(g.data[-1][:, :8], 5, axis=0)[ids]
        gates = [g.layer(row)[ids][:, ids] for row in m.LAYERS]
        check_reordering(g, x, ids)
        k = raw(x, cuts, gates, LAST)
        check_kernel(k)
        observed = np.array(doc[name]["response"]) / doc["unit"]
        assert 20 <= observed.shape[1] <= LAST
        np.testing.assert_allclose(
            k[:, : observed.shape[1]], observed, atol=2e-9, rtol=0
        )
        assert abs(k[0, 2, 0, 1] - k[0, 5, 1, 0]) < 1e-11
        # Same launch charge tables. The extra phase takes the copy off its line.
        perturbed = raw(np.exp(1j * np.pi * cuts[:, 0] / 4) * x, cuts, gates, 6)
        assert perturbed[0, 2, 0, 1] > 0.78
        assert perturbed[0, 5, 1, 0] < -1.76


def test_native_count_extension():
    doc = json.loads(Path(__file__).with_name("nine_scale.json").read_text())
    assert doc["unit"] == 10**9
    err = 25_000
    p = np.asarray(doc["P"]["response"])[:, :, 1, 1]
    n = np.asarray(doc["N"]["response"])[:, :, 2, 2]
    assert p[0, 0] == n[1, 0] == 0
    assert p[1, 0] == p[0, 1] == 4_014_485_078
    assert n[0, 0] == 3_108_004_969
    # Equal one-count responses for any time-invariant impulse/readout.
    assert p[1, 0] - p[0, 0] > 2 * (2_007_210_000 + err)
    assert n[0, 0] - n[1, 0] > 2 * (1_553_970_000 + err)
    # At one origin, positive oscillators below the sampling limit require
    # |K(2τ)| ≤ 2 K(τ). A frequency above π per count can evade that test.
    assert abs(p[0, 1]) - 2 * p[0, 0] > 3 * (1_338_130_000 + err)
    # Equal positive sine weights cancel at the first and add at the second.
    theta = np.array([np.pi / 3, 4 * np.pi / 3])
    gains = theta * p[0, 1] / np.sqrt(3)
    np.testing.assert_allclose(
        np.sin(np.outer([1, 2], theta)) @ (gains / theta),
        p[0, :2],
        rtol=0,
        atol=1e-5,
    )
