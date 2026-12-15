"""Independent transition forecasts, clock alias and the inactive charge line."""

import json
import numpy as np
from . import delayed_price as d

DATA = json.loads(d.OUT.read_text())
CLOCK = {
    p["field"]: np.array(p["reading"]["clock_gap"])
    for p in json.loads(d.t.GAP.read_text())["panels"]
}


def read(v):
    return (2 * np.asarray(v) / d.UNIT - 1) @ np.array([1, 1j])


def test_replay_and_isolated_charge():
    out = json.loads(json.dumps(d.report()))
    for x, y in zip(out.pop("trials"), DATA["trials"], strict=True):
        for name in x:
            assert np.max(abs(np.array(x[name]) - y[name])) <= (
                20 if name == "scan" else 1
            )
    assert out == {k: v for k, v in DATA.items() if k != "trials"}
    for f, clock in CLOCK.items():
        h, join, _ = d.t.operators(f)
        # Packed, four one-transfer words, twice transferred. The holding
        # price preserves all three subspaces, as does any diagonal impulse.
        assert not h[0, 1:].any() and not h[-1, :-1].any()
        values, vectors = np.linalg.eigh(h)
        assert clock.min() < -values[0] < clock.max() and abs(values[1]) < 1e-13
        assert not vectors[0, 0]
        assert abs(vectors[:, 0] @ join[:, 0]) > 0.45
        omega = np.pi / 2 - values[0]
        lines = np.linalg.eigvalsh(h[1:5, 1:5])
        np.testing.assert_allclose(
            lines - lines[0], [0, omega, omega, 2 * omega], atol=2e-14, rtol=0
        )


def test_transition_odds_and_held_scan():
    ages = np.asarray(d.STOPS)
    table = {}
    for row in DATA["trials"]:
        f = row["field"]
        angle = CLOCK[f].mean()
        omega = np.pi / 2 + angle
        first, second = read(row["single"])
        den = first * second
        assert abs(den) > 0.999
        p = np.array(row["excited"]) / d.UNIT
        assert np.all((0.00062 < p) & (p < 0.00063))
        bound = np.sqrt(np.prod(p / (1 - p)))
        c = read(row["separated"]) / den - 1
        np.testing.assert_allclose(abs(c), bound, atol=5e-12, rtol=0)
        pred = c[0] * np.exp(-1j * omega * ages)
        np.testing.assert_allclose(c, pred, atol=6e-12, rtol=0)
        # Independently read the upper line without a path reference.
        np.testing.assert_allclose(
            np.array(row["upper"]) / d.UNIT,
            1 - abs(den * (1 + pred)) ** 2,
            atol=2e-11,
            rtol=0,
        )
        alias = c[0] * np.exp(-1j * angle * ages)
        assert np.max(abs((alias - c)[ages % 4 == 0])) < 6e-12
        assert abs((alias - c)[1]) > 0.00088
        assert np.max(abs(read(row["unread"]) / den - 1)) < 5e-12
        assert abs(read(row["together"]) / den - 1) > 100 * bound
        k = read(row["scan"]) @ np.array([1, -1, 1j, -1j]) / 2 / den
        # Forecast magnitude without using the joint phase at any delay.
        delta = 2 * np.pi * np.array(d.BINS) / d.N - omega
        predicted = bound * abs(
            np.expm1(1j * d.N * delta) / (d.N * np.expm1(1j * delta))
        )
        np.testing.assert_allclose(abs(k), predicted, atol=3e-11, rtol=0)
        assert d.BINS[np.argmax(abs(k))] == (8204 if f == 0 else 8193)
        assert np.max(abs(k[:2])) < 2.7e-8
        assert max(abs(k)) > 0.00041
        table[f, row["overlap"]] = k
    for f in (0, -1):
        for length in (5, 7):
            np.testing.assert_allclose(
                table[f, length], table[f, 4], atol=3e-11, rtol=0
            )


def test_frequency_and_readout_budget():
    # |exp(ix)−exp(iy)| ≤ |x−y|, averaged over all waits.
    eps = 1e-8
    dw = 2 * max(abs(g - np.pi / 4) for g in (0.78539810, 0.78539822))
    dw += max(np.ptp(g) for g in CLOCK.values())
    assert dw < 1.31e-7
    assert (4 * np.sqrt(2) + 6 * 0.00064) / (0.999 - 6 * eps) < 7
    assert 0.00064 / (0.00061 * (1 - 0.00064)) < 2
    assert 0.00064 * (d.N - 1) / 2 * dw + 9 * eps < 1.5e-6
