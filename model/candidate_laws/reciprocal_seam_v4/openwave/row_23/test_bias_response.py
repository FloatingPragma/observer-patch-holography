"""Forecast the receiver, using two single-charge turns and reported frequencies."""

import json
from math import pi

import numpy as np

from . import bias_response as b

DATA = json.loads(b.OUT.read_bytes())
G = pi / 4
CHI = 1 / 108


def test_receipt():
    assert b.read() == DATA


def tip(q, f, sign):
    """Incoming sharp line, one changed comparison, then n unaltered counts."""

    def gap(u):
        d = (q * q - 2 * q * u) * CHI
        w = np.hypot(G, d / 2)
        return w, np.array([[-d / 2, -G], [-G, d / 2]]) / w

    w, r = gap(f)
    low = (np.eye(2) - r) / 2
    high = (np.eye(2) + r) / 2
    ray = (low if sign == 0 else high)[:, 0]
    u, s = gap(f - 1)
    driven = (np.cos(u) * np.eye(2) - 1j * np.sin(u) * s) @ ray / np.linalg.norm(ray)
    return (
        abs(low[1] @ driven + np.exp(-2j * w * np.arange(b.N)) * (high[1] @ driven))
        ** 2
    )


def fourier(raw):
    """Axes are frequency, setting and readout."""
    a, c, d, e = np.moveaxis(np.array(raw) / b.UNIT, 1, 0)
    return (a - c - 1j * (d - e)) / 2


def forecast(trial, sign):
    f = trial["field"]
    x = tip(-3, f, 0)
    y = tip(1, 3 if f == 0 else 0, sign)
    p = np.stack(((1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y), axis=1)
    # The receiver crosses seven cuts. Their initial signed sum gives the offset.
    base = sum(
        1 - 2 * i
        for i in ([2, 3, 3, 0, 0, 0, 0] if f == 0 else [2, 2, 2, -1, -1, 0, 0])
    )
    prices = CHI * (base + np.array([0, 2, -6, -4]))
    signals = p @ np.exp(-1j * np.outer(prices, b.DWELLS))
    return prices, signals, np.stack((x, y), axis=1)


def test_unfitted_phases_and_delay_control():
    for trial in DATA["trials"]:
        for sign, arm in enumerate(trial["arms"]):
            prices, signals, tips = forecast(trial, sign)
            table = 2 * np.array(trial["sharp_ports"]) / b.UNIT - 1
            np.testing.assert_allclose(
                -np.angle(table[:, 0] + 1j * table[:, 3]), prices, rtol=0, atol=2e-12
            )
            expected = np.column_stack(
                ((1 + signals.real) / 2, (1 + signals.imag) / 2, tips)
            )
            pulse = np.zeros(b.N)
            pulse[0], pulse[b.LAG] = 1, -1
            changed = signals * np.exp(-1j * b.EXTRA * np.outer(pulse, b.DWELLS))
            assert np.max(abs(changed[:, 1:] - signals[:, 1:])) < 1e-14
            short = (1 + np.column_stack((changed[:, 0].real, changed[:, 0].imag))) / 2
            for name, data in (("native", expected), ("control_short", short)):
                spectrum = np.fft.fft(data, axis=0) / b.N
                for j, k in enumerate(b.BINS):
                    z = spectrum[k]
                    pred = data.mean(axis=0) + np.stack(
                        (z.real, -z.real, -z.imag, z.imag)
                    )
                    assert np.max(abs(pred - np.array(arm[name][j]) / b.UNIT)) < 3e-11


def decode(trial, arm):
    """No Hamiltonian, propagation, charge coefficient or stationary line used."""
    table = 2 * np.array(trial["sharp_ports"]) / b.UNIT - 1
    calibrated = table[:, 0] + 1j * table[:, 3]
    inverse = np.linalg.inv(table[:, [1, 4, 2, 5]])
    assert np.linalg.norm(inverse, np.inf) < 2.04
    obs = fourier(arm["native"])
    weights = 2 * obs[:, [1, 4, 2, 5]] @ inverse
    price = weights @ (-np.angle(calibrated))
    pred = weights @ calibrated
    assert np.max(abs(2 * (obs[:, 0] + 1j * obs[:, 3]) - pred)) < 1e-11
    altered = fourier(arm["control_short"])
    miss = 2 * (altered[:, 0] + 1j * altered[:, 1]) - pred
    return price, obs[:, 6], obs[:, 7], abs(miss)


def test_mixed_work_and_positive_control():
    for trial in DATA["trials"]:
        W, x, y, miss = np.array(
            [decode(trial, arm) for arm in trial["arms"]]
        ).transpose(1, 0, 2)
        assert np.max(abs(x[0] - x[1])) < 1e-12
        assert np.max(abs(y[0] + y[1])) < 1e-12
        assert np.min(abs(-6 * x + 2 * y)) > 0.00125
        assert np.max(abs(W / (-6 * x + 2 * y) - CHI)) < 1e-10
        assert np.max(abs(W.mean(axis=0) / (-6 * x[0]) - CHI)) < 1e-10
        if trial["field"] == 0:
            apparent = (W / (-6 * x)).real
            assert apparent[0, 2] < -0.00787 and apparent[1, 2] > 0.02639
            assert 0.00931 < apparent[0, 3] < 0.00932
        assert np.min(abs(miss[:, 2:])) > 4.5e-6


def test_activation_does_not_set_the_oscillation():
    # Compare with the independent contact clocks in research/native_pairs.
    for f, bounds, pair in (
        (0, (0.040562198, 0.040562201), (8204, 8196)),
        (-1, (0.013766092, 0.013766095), (8193, 8192)),
    ):
        gap = np.array([9 + 6 * f, -5 if f == 0 else 1]) * CHI
        beat = np.hypot(2 * G, gap)
        assert np.array_equal(np.rint(b.N * beat / (2 * pi)), pair)
        m = G + (gap[0] - beat[0]) / 2
        assert bounds[0] < m < bounds[1]
        # Compare the native kick to the one-count sum of two-term projections
        # with both directions unfixed by any time-series fit.
        for i, (q, field) in enumerate(((-3, f), (1, 0 if f else 3))):
            delta = np.diff(tip(q, field, 0))
            assert (
                np.max(abs(delta[:-2] + delta[2:] - 2 * np.cos(beat[i]) * delta[1:-1]))
                < 2e-12
            )


def test_joint_gap_predicts_held_receiver():
    gap = json.loads(
        (b.OUT.parent.parent / "row_02/charged_pair/gap.json").read_bytes()
    )
    angles = 2 * pi * np.array(b.BINS) / b.N
    for trial in DATA["trials"]:
        f = trial["field"]
        panel = next(x for x in gap["panels"] if x["field"] == f)
        work = np.mean([decode(trial, arm)[0] for arm in trial["arms"]], axis=0)
        i = 2 if f == 0 else 0

        def held(omega):
            d = np.cos(angles) - np.cos(omega)
            assert min(abs(d)) > 5e-5
            # Two real end corrections determined by one calibrated complex bin.
            z = work[i]
            shape = z.real + z.imag * (
                np.exp(1j * angles) - np.cos(angles[i])
            ) / np.sin(angles[i])
            return shape * d[i] / d

        for delta in panel["reading"]["clock_gap"]:
            assert max(abs(held(2 * G + delta) - work)) < 4.1e-10
            for g in (0.78539810, 0.78539822):
                pred = held(2 * g + delta)
                assert max(abs(pred - work)) < 1.3e-6
                assert max(abs(pred)) / abs(work[i]) < 16
        if f == -1:
            for delta in gap["equal_gap"]:
                assert abs(held(2 * G + delta)[1] - work[1]) > 0.0004
