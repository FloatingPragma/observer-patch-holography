"""Check the two independent inversions, a changed waiting phase and trigger limits."""

import json
from math import acos, cos, hypot, pi, sin, sqrt

import numpy as np
import pytest
from flint import acb, arb

from . import transfer_scale as t


def test_receipt():
    def compare(old, new):
        if isinstance(old, dict):
            assert old.keys() == new.keys()
            for k in old:
                compare(old[k], new[k])
        elif isinstance(old, list) and isinstance(old[0], dict):
            for left, right in zip(old, new, strict=True):
                compare(left, right)
        elif isinstance(old, str):
            assert old == new
        else:
            np.testing.assert_allclose(old, new, atol=1e-11, rtol=0)

    saved = json.loads(t.OUT.read_text())
    compare(saved, t.report())
    g, chi = t.sm.calibration()
    raw = saved["sharp"]
    for k, b in zip(("even", "odd"), raw["bins"], strict=True):
        item = saved[k]
        expected = [
            g,
            chi,
            chi,
            b["neutral_gap"],
            b["live_gap"],
            b["live_gap"],
            item["transfer"],
            item["live_rates"][2][2],
        ]
        forecast = item["forecast"]
        np.testing.assert_allclose(
            [
                item["live"]["g"],
                item["live"]["chi"],
                b["abs_price"],
                item["neutral"]["gap"],
                item["live"]["gap"],
                forecast["gap"],
                forecast["transfer"],
                forecast["outer_six"],
            ],
            expected,
            atol=1e-11,
            rtol=0,
        )
    np.testing.assert_allclose(
        raw["held_ten"],
        [raw["neutral_rates"][4], raw["live_rates"][4]],
        rtol=0,
        atol=1e-11,
    )


@pytest.mark.parametrize(("label", "parity"), [("even", 1), ("odd", -1)])
def test_direct_mode_transfer_and_launch_flip(label, parity):
    data = json.loads(t.OUT.read_text())[label]
    x, y, z = data["neutral"]["axis"]
    ray = np.array([1 + z, x + 1j * y]) / np.sqrt(2 * (1 + z))
    for charged in (False, True):
        sector, order = t.panel(charged)
        assert [sum(i * i for i in sector.fluxes[j]) for j in order] == (
            [14, 6, 6, 14] if charged else [0] * 4
        )
        modes = t.frame(order, parity)
        source = modes @ ray
        detector = modes @ np.array([-ray[1].conjugate(), ray[0]])
        for flip in (False, True):
            if flip and not charged:
                continue
            outgoing = sector.evolve(2, source[sector.swaps[0]] if flip else source)
            expected = data["booked_transfer" if flip else "transfer"] if charged else 0
            assert abs(abs(np.vdot(detector, outgoing)) ** 2 - expected) < 1e-12
    rates = data["booked_launch_rates"]
    assert abs(rates[2] - data["live_rates"][0][2]) < 1e-12
    if parity == 1:
        np.testing.assert_allclose(rates, data["live_rates"][0], rtol=0, atol=1e-12)
    else:
        assert data["booked_transfer"] > 0.68 and data["transfer"] < 0.002


def test_independent_delays_and_changed_price():
    # Change the two middle phases arbitrarily. Increase only the odd price.
    bins = []
    for theta, chi in [(-0.25, 1 / 108), (0.32, 1.25 / 108)]:
        h = np.array([[4 * chi, -pi / 4], [-pi / 4, -4 * chi]])
        w, q = np.linalg.eigh(h)
        period = (
            q
            @ np.diag(np.exp(-1j * w))
            @ q.T
            @ np.diag(np.exp([1j * theta, -1j * theta]))
        )
        launches = np.array([[1, 1], [1, 1j], [np.sqrt(2), 0]]).T / np.sqrt(2)
        rates = np.array(
            [
                abs(np.linalg.matrix_power(period, j)[0] @ launches) ** 2
                for j in range(1, 5)
            ]
        )
        reads = t.decode(rates)
        np.testing.assert_allclose(
            [reads["middle"], reads["chi"], reads["g"]],
            [theta, chi, pi / 4],
            rtol=0,
            atol=1e-12,
        )
        bins.append((cos(reads["gap"]), 1 - rates[0, 2], rates[:, 2]))
    recovered = t.sharp_bins((bins[0][2] + bins[1][2]) / 2)
    np.testing.assert_allclose(
        recovered, sorted([b[:2] for b in bins], reverse=True), atol=1e-11, rtol=0
    )


def test_three_sharp_rates_leave_different_prices():
    rates = json.loads(t.OUT.read_text())["sharp"]["live_rates"]
    (x, a), (y, b) = t.sharp_bins(rates)
    mean, dev = (x + y) / 2, (x - y) / 2
    predicted = np.ones(4)
    w = hypot(pi / 4, 0.1)
    for direction, p in [(1, 0.5001), (-1, 0.4999)]:
        point = mean + direction * dev * sqrt((1 - p) / p)
        hop = (a + b) * p
        # Achievable by a short detuning and a stationary diagonal phase.
        assert (pi * sin(w) / (4 * w)) ** 2 < hop < min(0.5, (1 - point) / 2)
        half = acos(point) / 2
        predicted -= hop / 2 * (np.sin(half * np.arange(1, 5)) / sin(half)) ** 2
    np.testing.assert_allclose(predicted[:3], rates[:3], rtol=0, atol=1e-12)
    assert abs(predicted[3] - rates[3]) > 1e-5


def test_interval_resolution():
    receipt = json.loads(t.OUT.read_text())
    neutral, live = [
        t.sharp_bins([arb(v, "1e-8") for v in receipt["sharp"][k][:4]], arb.sqrt)
        for k in ("neutral_rates", "live_rates")
    ]
    for (_, a), (_, b) in zip(neutral, live, strict=True):
        g = a.sqrt().asin()

        def rate(price, g=g):
            w = (g * g + 16 * price * price).sqrt()
            return (g * w.sin() / w) ** 2

        assert rate(arb(1) / 120) > b > rate(arb(1) / 98)
    for label in ("even", "odd"):
        for kind in ("neutral_rates", "live_rates"):
            rows = [
                [2 * arb(p, "1e-5") - 1 for p in row]
                for row in receipt[label][kind][:2]
            ]
            xy = t.transverse(rows, acb(0, 1))
            a, b = rows
            y = ((1 - a[2]) / 2).sqrt()
            w = (xy.imag / (2 * y)).acos()
            price = -xy.real * w / (8 * y * w.sin())
            assert 0.7852 < y * w / w.sin() < 0.7856
            if kind == "neutral_rates":
                assert abs(price) < 0.000008
                if label == "even":
                    g = (
                        (
                            a[2]
                            - b[2]
                            - sum(x * (x - z) for x, z in zip(a, b, strict=True))
                        )
                        / (2 * (1 - a[2]))
                    ).acos() / 2
            else:
                assert 0.00924 < price < 0.00928
                if label == "even":
                    d = 4 * price

    def held(detuning):
        w = (g * g + detuning**2).sqrt()
        theta = g - detuning
        half = (w.cos() * theta.cos() + detuning * w.sin() * theta.sin() / w).acos()
        return 1 - (g * w.sin() / w * (3 * half).sin() / half.sin()) ** 2

    assert 0.9857 < held(d) < 0.9860
    assert 0.9778 < held(5 * d / 4) < 0.9782
