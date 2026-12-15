"""Reconstruct the two scales from three early frequencies, without trajectory data."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import virtual_scale as v

DATA = json.loads(v.OUT.read_bytes())
G = pi / 4


def test_receipt():
    assert DATA == v.read()


def unpack(row):
    p, odd, even3, odd3 = np.array(row["survival_odd_even3_odd3"]) / v.UNIT
    r = np.sqrt(p)
    t = 1 - p
    x = (p**3 + t * t - 2 * np.array([even3, odd3])) / (2 * t * r**3)
    return r, x[0] + 1j * x[1], G * (1 - 2 * odd) / t


def test_three_readings_and_signed_price():
    for row in DATA["trials"]:
        r, x, delta = unpack(row)
        assert abs(abs(x) - 1) < 1e-11
        assert abs(delta + 8 * row["bias"] / 108) < 3e-12
        # Independent local two-level calculation, in units of the middle wait.
        h = np.hypot(G, delta / 2)
        w = np.exp(-1j * (G + delta / 2))
        a = w * (np.cos(h) + 1j * delta * np.sin(h) / (2 * h))
        d = w * (np.cos(h) - 1j * delta * np.sin(h) / (2 * h))
        assert abs(r - abs(a)) < 1e-12
        assert abs(x - np.exp(-1j * delta) * d / abs(d) * (abs(a) / a) ** 2) < 1e-11


def test_forecasts_and_inverse():
    for row in DATA["trials"]:
        r, x, _ = unpack(row)
        delayed = []
        for parity in (1, -1j):
            y = parity * x
            first = np.zeros(2 * v.LENGTH, complex)
            first[1] = r
            first[3::2] = -(1 - r * r) * y * (r * y) ** np.arange(v.LENGTH - 1)
            # Undo extraction at every previous visit for the free-stop test.
            free = [1]
            for n in range(1, 18):
                free.append(first[1 : n + 1] @ np.array(free[::-1]))
            delayed.append((first, free[-1]))
        forecast = sum(
            sign * np.array([1, (-1) ** i]) * 0.5 for i, (_, sign) in enumerate(delayed)
        )
        np.testing.assert_allclose(
            abs(forecast) ** 2, np.array(row["free17"]) / v.UNIT, atol=2e-10, rtol=0
        )
        rate = np.array(row["frequency_ports"]) * v.LENGTH / v.UNIT
        for k, actual, raw in zip(v.PITCHES, rate, row["parity_ports"], strict=True):
            z = np.exp(1j * k * pi / 8)
            y = z * z * x * np.array([1, -1j])
            u = (r - y) / (1 - r * y)
            np.testing.assert_allclose(abs(u), 1, atol=1e-10, rtol=0)
            predicted = abs(np.array([u[0] + u[1], u[0] - u[1]]) / 2) ** 2
            np.testing.assert_allclose(actual, predicted, atol=2e-10, rtol=0)
            # Recover each encounter phase from finite parity returns.
            wt = z ** np.arange(0, 2 * v.LENGTH - 1)
            measured = (
                np.array(raw)
                @ np.array([1, -1, 1j, -1j])
                * np.sqrt(2 * v.LENGTH)
                / v.UNIT
            )
            np.testing.assert_allclose(
                measured, [a[1:] @ wt for a, b in delayed], rtol=0, atol=4e-11
            )
            phase = (r - measured) / (1 - r * measured)
            assert abs(phase[1] / phase[0] + 1j) < 3e-10
        if row["bias"] == 0:
            assert abs(rate[0, 1] - rate[2, 1]) < 1e-9
        else:
            assert (rate[0, 1] - rate[2, 1]) * row["bias"] > 0.265
        # Discarding the phase of each delay retains the total power only.
        marked = np.array(row["marked"]) * v.LENGTH / v.UNIT
        expected = (1 - r * r) ** 2 * (1 / 2 + r * r + (r**4) / 2) / (1 - r**8)
        assert abs(marked[1] - expected) < 1e-10


def test_conjugation_and_precision():
    _, links = v.wiring()
    s, _ = v.book(links, 1)
    b, _ = v.book(links, -1)
    assert s.words == b.words
    sign = np.array(
        [(-1) ** sum(y > x for i, x in enumerate(w) for y in w[:i]) for w in s.words]
    )
    for k in [0, 1]:
        # Sign flips every off-diagonal exchange on the six distinct words.
        u = expm(-1j * (s._generator([k]) - np.eye(6) * (G + 18 / 108)))
        z = expm(-1j * (b._generator([k]) - np.eye(6) * (G + 2 / 108)))
        np.testing.assert_allclose(
            u, z.conj() * np.outer(sign, sign), rtol=0, atol=1e-14
        )
    assert 0.708 ** (v.LENGTH - 1) / (1 - 0.708) < 1e-11
    # Lipschitz estimate for K=(2 sqrt(p) S - 1 - p)/(1-p).
    assert (2 + 0.27 + 0.38) / 0.35 < 8
    assert 2 * 0.708 / 0.499 < 2.84
    assert (1.415 / 0.706 + 1) / 0.499 + (2 * 0.708 * 1.415 + 1.501) / 0.499**2 < 21


def test_incident_frequency_and_fixed_detector():
    _, links = v.wiring()
    for row in DATA["trials"]:
        s, _ = v.book(links, row["bias"])
        port = np.flatnonzero(np.asarray(s.words)[:, s.owners.index(5)] == 5)
        steps = [expm(-1j * s._generator(layer)) for layer in s.layers]
        ref = steps[0][0, 0]
        matrix = v.circuit(steps, port, ref / abs(ref))
        np.testing.assert_allclose(
            matrix.conj().T @ matrix, np.eye(len(matrix)), atol=1e-12, rtol=0
        )
        trials = row["source"]
        actual = np.array(trials["orders_and_late"]) / v.UNIT
        np.testing.assert_allclose(actual.sum(1), 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(
            trials["last"], row["frequency_ports"], rtol=0, atol=1
        )
        # Reconstruct the two temporal phases from an unsent copy.
        signs = np.asarray(trials["bright"]) * 2 / v.UNIT - 1
        phase = signs[:, 0] + 1j * signs[:, 1]
        np.testing.assert_allclose(
            phase, np.exp(-2j * np.pi * np.array(v.PITCHES) / 8), atol=2e-12, rtol=0
        )
        r, x, _ = unpack(row)
        lag = np.arange(v.LENGTH)
        y = x**lag
        paths = -(1 - r * r) * r ** (lag - 1) * y
        paths[0] = r
        swap = paths * (1 - (-1j) ** lag) / 2
        same = paths - swap
        weights = (v.LENGTH - lag) / v.LENGTH
        for k, order in enumerate((same, swap)):
            marked = abs(order) ** 2 @ weights
            assert abs(marked - trials["unread_label"][k] / v.UNIT) < 2e-10
            # Use input pitch, with the delayed amplitudes predicted at counts 1,3.
            packet = np.cumsum(order[None, :] / phase[:, None] ** lag, axis=1)
            expected = (abs(packet) ** 2).mean(axis=1)
            np.testing.assert_allclose(expected, actual[:, k], atol=2e-10, rtol=0)
        if row["bias"]:
            assert (actual[0, 1] - actual[2, 1]) * row["bias"] > 0.249


def test_source_fidelity_and_signal_error():
    # The shift is on 80 input slots. The physical guide still has two links.
    step = np.roll(np.eye(v.LENGTH), -1, axis=0)
    gap = 1 - np.cos(2 * pi / v.LENGTH)
    for k in v.PITCHES:
        y = np.exp(2j * k * pi / 8)
        e = np.linalg.eigvalsh((y * step + y.conjugate() * step.T) / 2)
        np.testing.assert_allclose(e[-2:], [1 - gap, 1], atol=1e-13, rtol=0)
    assert np.sqrt(2 * np.sqrt(2) * 1e-6 / gap) < 0.031
    # Normalize the recovered x. Its phase-factor error is <= 24 eps.
    decay = 1 - 0.708
    amp = 1 / decay + 0.501 * (1 + 24) / decay**2
    assert 2 * (0.501 / decay) * amp < 530
