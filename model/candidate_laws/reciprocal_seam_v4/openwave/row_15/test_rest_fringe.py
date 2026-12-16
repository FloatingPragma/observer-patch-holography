"""Native path, independent integer stationary arms and a common inertia test."""

import json
from math import asin, atan, cos, sqrt

import numpy as np
import pytest

from . import rest_fringe as r


DATA = json.loads(r.OUT.read_text())


@pytest.fixture(scope="module")
def guide():
    s, pos, ext = r.apparatus()
    assert ext == DATA["exterior"]
    net = {}
    for a, b, k in ext:
        net[a] = net.get(a, 0) + k
        net[b] = net.get(b, 0) - k
    assert {a: v for a, v in net.items() if v} == {1: -3, 2: -3} | dict(
        zip(s.owners, s.exterior, strict=True)
    )
    for p, f in zip(pos, s.fluxes, strict=True):
        assert list(f) == [2 if r.EDGES.index(edge) < p[0] else -2 for edge in s.edges]
    return s, pos


def integer_mode(p, n):
    """Original ordered product at t=1/2 clearing all denominators."""
    a, b = 1, 0
    for j, x in enumerate(sorted(p[:n]), 1):
        m = 2 * j - n
        k, e = divmod(int(x), 2)
        d = ((m - 2) ** 2 + 1) ** k * (m * m + 1) ** (5 - k - e)
        a, b = a * d, b * d
        if e:
            u, v = m * (m - 2) - 1, 2 - 2 * m
            a, b = a * u - b * v, a * v + b * u
    return a, b


def test_integer_readings(guide):
    s, pos = guide
    columns = [
        np.array([integer_mode(p, n) for p in pos], dtype=object) for n in (1, 2, 3)
    ]
    index = np.flatnonzero((pos == [4, 5, 6]).all(axis=1)).item()
    current = np.stack(columns)
    sq = np.sum(current**2, axis=(1, 2))
    before = current
    for step in (1, 2):
        previous = current
        for layer in s.layers:
            for j in layer:
                x, y = current.transpose(2, 0, 1)
                u, v = x[:, s.swaps[j]], y[:, s.swaps[j]]
                current = np.stack([x + y + u - v, y - x + u + v], axis=2)
        scale = 2 ** (9 * step)
        for n, (a, b) in enumerate(previous[:, index], 1):
            # Lambda = ((n-i)/(n+i))^2. Check both components exactly.
            d, e = n * n - 1, 2 * n
            u, v = d * d - e * e, -2 * d * e
            z = current[n - 1, index] * (n * n + 1) ** 2
            assert list(z) == [512 * (a * u - b * v), 512 * (b * u + a * v)]
        if step == 1:
            for i, min_order in enumerate((27231, 14694)):
                active = pos[:, 0] < pos[:, i + 1]

                def overlap(m):
                    a, b = m[i, active].T
                    x, y = m[i + 1, active].T
                    return np.array([a @ x + b @ y, a @ y - b @ x], dtype=object)

                diff = overlap(current) - scale**2 * overlap(before)
                assert (diff @ diff) * 100000**2 > min_order**2 * scale**4 * sq[i] * sq[
                    i + 1
                ]


def test_positions_and_delayed_forecast(guide):
    s, pos = guide
    for pair, row in DATA["rows"].items():
        n = int(pair[0])
        K = int(pair[2:]) if "@" in pair else 0
        a = r.packet(pos, n, 0)
        b = r.packet(pos, n if K else n + 1, K)
        observed = r.read(s, pos, a, b, min(n, 2))
        for key in ("norm2", "rates"):
            np.testing.assert_allclose(row[key], observed[key], rtol=0, atol=1e-12)
        held = observed["rates"][2][0]
        observed["rates"][2][0] = [np.nan] * 4
        reading = r.decode(observed)
        np.testing.assert_allclose(held, reading["forecast"], rtol=0, atol=1e-12)
        np.testing.assert_allclose(row["forecast"], held, rtol=0, atol=1e-12)
        expected = 4 * atan(1 / n) - (
            2 * atan(1 / n) + 2 * asin(cos(K / 2) / sqrt(n * n + 1))
            if K
            else 4 * atan(1 / (n + 1))
        )
        assert abs(reading["phase"] - expected) < 1e-12
        assert abs(reading["pitch"] - K) < 1e-12
        assert abs(reading["min_cross"] - row["min_cross"]) < 1e-12
        assert abs(reading["order_change"] - row["order_change"]) < 1e-12
        if not K:
            incoherent = (abs(a) ** 2 + abs(b) ** 2) / 2
            assert (
                abs(incoherent[(pos == [4, 5, 6]).all(axis=1)].item() - held[1]) > 0.002
            )


def test_motion_discriminator():
    def phase(key):
        row = DATA["rows"][key]
        return row["phase"], 2 * asin(2 * r.EPS / row["min_cross"])

    a, b = phase("12"), phase("23")
    assert a[0] - b[0] - a[1] - b[1] > 0.70

    def h(g, x, y):
        assert g > 0 and x > y > 0 and 2 * g + y - x > 0
        return (2 * g + y - x) / (1 / y - 1 / x)

    for sign in ("+", "-"):
        motion = [phase(str(n) + "@" + sign + "1") for n in (1, 2, 3)]

        def bound(g, j, side):
            def change(pair, e):
                return pair[0] + e * pair[1]

            return h(
                change(g, side), change(motion[j], -side), change(motion[j + 1], side)
            )

        assert bound(a, 0, -1) > 0.466
        assert bound(b, 1, 1) < 0.367
        # A genuine relativistic control with nonlinear common momentum.
        positive = [sqrt(n * n + 0.64) - n for n in (1, 2, 3)]
        for x, y in zip(positive, positive[1:]):
            assert abs(h(1, x, y) - 0.64) < 1e-12


def test_independent_zeros_and_held_third():
    record = DATA["independent_offsets"]
    assert record["rate_error"] == r.TIGHT_RATE == 4e-8
    assert record["phase_error"] == r.ANGLE == 0.00025
    for K in (-1, 1, -3, 3):
        readings = [r.decode(DATA["rows"][f"{n}@{K:+d}"]) for n in (1, 2, 3)]
        for reading in readings:
            assert 2 * asin(2 * r.TIGHT_RATE / reading["min_cross"]) < r.ANGLE
        x, y, z = [row["phase"] for row in readings]
        forecast = r.predict_third(x, y)
        for key, bounds in forecast.items():
            np.testing.assert_allclose(
                bounds, record["predictions"][str(K)][key], rtol=0, atol=1e-12
            )
        if abs(K) == 1:
            assert forecast["mass"][1] < 2.273
            # Resolving the third arm at this smaller pitch needs sharper phases.
            assert forecast["third"][0] < z < forecast["third"][1]
            assert r.predict_third(x, y, 1e-7)["third"][0] - z - 1e-7 > 4e-7
        else:
            assert forecast["mass"][0] > 2.742
            assert forecast["third"][0] - z - r.ANGLE > 0.00018

        # Independent branch offsets and nonlinear common momentum pass.
        mass = 1.7
        increments = []
        for n, offset in enumerate((3.1, -0.5, 2.9), 1):
            at_rest = offset - n * mass
            moving = offset - sqrt((n * mass) ** 2 + K**2 + K**4 / 20)
            increments.append(at_rest - moving)
        positive = r.predict_third(*increments[:2])
        for key, value in (("mass", mass), ("third", increments[2])):
            lo, hi = positive[key]
            assert lo < value < hi
