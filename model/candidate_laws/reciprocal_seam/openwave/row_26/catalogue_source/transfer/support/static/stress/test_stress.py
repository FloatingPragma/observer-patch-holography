"""Whole split amplitudes, held charge interactions and a bridge ambiguity."""

from cmath import phase
import json

import numpy as np
import pytest
from . import read as r


@pytest.fixture(scope="module")
def record():
    return json.loads((r.HERE / "readings.json").read_text())


def test_replay(record):
    assert json.loads(json.dumps(r.run())) == record


def banks(m, drive, cost, gains=None):
    # Controlled symmetric spread of incoming commuting electric readings.
    # The same final magnetic unitary on both compared branches cancels.
    rng = np.random.default_rng(15)
    signs = rng.normal(scale=0.5, size=(4, m))
    E = np.vstack([signs, -signs])
    bits = np.array(
        [[int(bool(i & (1 << j))) for j in range(m)] for i in range(1 << m)]
    )
    incoming = E + np.asarray(drive)
    if gains is None:
        gains = np.ones(m)
    actions = (
        np.sum((incoming[:, None, :] + bits[None, :, :]) ** 2 * gains, axis=2) / 108
        + np.array(cost) / 3
    )
    amps = np.exp(-1j * actions) / np.sqrt(len(E) * (1 << m))
    pairs = {}
    for j, b in r.edges(m):
        u = amps[:, b]
        v = amps[:, b | (1 << j)]
        mass = np.linalg.norm(u) ** 2 + np.linalg.norm(v) ** 2
        assert abs(mass - 2.0 ** (1 - m)) < 1e-14
        x = np.linalg.norm(u + v) ** 2 / (2 * mass)
        y = np.linalg.norm(u - 1j * v) ** 2 / (2 * mass)
        pairs[j, b] = complex(2 * x - 1, 2 * y - 1)
    return pairs


def test_arbitrary_sector_and_cycle_rejection(record):
    rng = np.random.default_rng(136)
    for row in record["cuts"]:
        m = len(row["contacts"])
        u = row["directed_preload"]
        costs = rng.uniform(-0.02, 0.02, size=1 << m)
        a = banks(m, [0] * m, costs)
        b = banks(m, u, costs)
        gains, found = r.invert(m, u, a, b)
        assert all(abs(x - 1 / 108) < 1e-12 for x in gains.values())
        for mask in found:
            assert (
                abs(found[mask] - mask.bit_count() / 36 - costs[mask] + costs[0])
                < 1e-12
            )
        a[0, 0] *= np.exp(0.01j)
        b[0, 0] *= np.exp(0.01j)
        with pytest.raises(AssertionError):
            r.invert(m, u, a, b)


def test_both_preload_ratios_and_the_full_beat_miss_an_interaction(record):
    row = next(x for x in record["cuts"] if x["centres"] == list(r.star.MAIN))
    t = row["directed_preload"]
    m = len(t)
    a, b = [
        next(i for i, x in enumerate(row["contacts"]) if x[0] == d) for d in (919, 918)
    ]
    clean = [0.0] * (1 << m)
    cost = [float(((s >> a) & 1) != ((s >> b) & 1)) / 72 for s in range(1 << m)]
    assert cost[0] == cost[-1]
    signals = [(banks(m, [0] * m, c), banks(m, t, c)) for c in (clean, cost)]
    hits = 0
    for edge in signals[0][0]:
        v, w = signals
        assert abs(w[1][edge] / w[0][edge] - v[1][edge] / v[0][edge]) < 1e-12
        diff = phase(w[0][edge] / v[0][edge])
        if abs(diff) > 1e-10:
            hits += 1
            assert abs(abs(diff) - 1 / 216) < 1e-12
    assert hits == 64


def test_no_bridge_calibration_from_cycles(record):
    missing = []
    for row in record["cuts"]:
        for j in row["unresolved"]:
            assert row["directed_preload"][j] == 0
            missing.append(row["contacts"][j])
    assert len(missing) == 2


def test_matching_ward_and_control():
    # A matching has independent endpoint divergences. A triangle need not.
    D = np.vstack((np.eye(6), -np.eye(6)))
    force = np.arange(18).reshape(6, 3)
    assert np.sum((D @ force) ** 2) == 2 * np.sum(force**2)
    triangle = np.eye(3) - np.roll(np.eye(3), 1, axis=0)
    assert not np.any(triangle @ np.ones(3))


def test_gain_response_amid_unseen_charge_costs(record):
    rng = np.random.default_rng(431)
    for row in record["cuts"]:
        if row["unresolved"]:
            continue
        t = row["directed_preload"]
        m = len(t)
        rates = rng.uniform(-0.7, 0.7, m)
        slopes = rng.uniform(-0.3, 0.3, 1 << m)
        prices = []
        for s in (-0.015, 0.015):
            costs = s * slopes
            scales = 1 + s * rates
            g, total = r.invert(
                m, t, banks(m, [0] * m, costs, scales), banks(m, t, costs, scales)
            )
            np.testing.assert_allclose(
                [108 * g[i] for i in range(m)], scales, rtol=0, atol=1e-12
            )
            prices.append(total[(1 << m) - 1] - 3 * sum(g.values()))
        assert abs((prices[1] - prices[0]) / 0.03 - slopes[-1] + slopes[0]) < 1e-11
