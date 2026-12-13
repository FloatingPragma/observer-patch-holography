"""Predict the long-guide echo from its free return and the short-guide port."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import charged_onset_echo as e

SHORT = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())
RAW = Path(e.m.__file__).with_suffix(".json").read_bytes()
SOURCE = json.loads(RAW)


def receiver(times, angles, index):
    design = np.exp(-1j * np.outer(times, angles))
    row = np.linalg.pinv(design)[index]
    target = np.zeros(len(angles))
    target[index] = 1
    np.testing.assert_allclose(row @ design, target, rtol=0, atol=1e-12)
    return row


def calibration(n):
    ref = SOURCE["guides"][str(n)]["calibration"]["reference"]
    k = np.pi * np.arange(n) / n
    q = np.pi / 2 - 2 * np.arcsin(np.cos(k) / np.sqrt(2))
    np.testing.assert_allclose(ref["angles"], q, rtol=0, atol=1e-12)
    row = receiver(np.arange(37), q, 1)
    assert sum(abs(row)) < 1.5
    p = (row @ e.overlaps(ref["ports"][:37])).real
    c = np.cos(k[1])
    assert abs(p - (1 + c / np.sqrt(2 - c**2)) / n) < 1e-12
    gaps = np.sort((q[:, None] - q).ravel())
    assert np.sum(abs(gaps - q[1]) < 1e-10) == 1
    omega = gaps[np.r_[True, np.diff(gaps) > 1e-9]]
    assert len(omega) == {6: 23, 12: 83}[n]
    delays = np.arange(1, {6: 33, 12: 129}[n])
    row = receiver(delays, omega, len(omega) // 2 + 1)
    assert sum(abs(row)) < {6: 1.5, 12: 1.02}[n]
    return p, row


def held_ports(t):
    # Full 12-seat propagation, same first-link closure and both phase flags.
    chart = SOURCE["chart"]
    paths = SOURCE["guides"]["12"]["panels"]["broad"]["closures"]
    assert paths[0] == [1, [32, 70, 29, 17, 14]]
    assert paths[0] == SOURCE["guides"]["6"]["panels"]["broad"]["closures"][0]
    zero = np.zeros(11, dtype=int)
    field = zero.copy()
    field[0] = t
    free, order = e.m.sector(chart, zero)
    driven, _ = e.m.sector(chart, field)
    assert free.words == driven.words and free.layers == driven.layers
    assert 0 not in order[list(free.layers[0])]

    def gate(s, h, layer):
        price = e.m.exterior_square(chart, paths, h) / 108
        return np.exp(-1j * price) * expm(-1j * s._generator(layer))

    first, second, third = free.layers
    idle = gate(free, zero, first)
    pulse = gate(driven, field, first)
    tail = gate(free, zero, third) @ gate(free, zero, second)
    v = np.ones(12) / np.sqrt(12)
    arms = tail @ np.stack([idle @ v, pulse @ v], axis=1)
    rows = []
    for _ in range(128):
        rows.append([e.readouts(idle @ x, pulse @ x) for x in arms.T])
        arms = tail @ idle @ arms
    return np.array(rows)


def contrast(ports, row):
    off, on = map(e.overlaps, np.asarray(ports).transpose((1, 0, 2)))
    return abs(row @ (on - off)), abs(off[0])


SAVED = Path(__file__).with_name("held_echo.json")
UNIT = 10**9


def capture():
    return dict(
        unit=UNIT,
        manifest_sha256=SHORT["manifest_sha256"],
        free_sha256=sha256(RAW).hexdigest(),
        short_sha256=sha256(
            Path(e.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        holders=SOURCE["chart"]["holders"],
        ports={
            str(t): np.rint(UNIT * held_ports(t)).astype(int).tolist() for t in (9, 10)
        },
    )


def test_receipt():
    record = capture()
    stored = json.loads(SAVED.read_bytes())
    ports, saved = record.pop("ports"), stored.pop("ports")
    assert record == stored
    assert ports.keys() == saved.keys()
    for k, rows in ports.items():
        assert np.shape(saved[k]) == (128, 2, 2)
        assert np.max(abs(np.asarray(rows) - saved[k])) <= 1


def test_transfer():
    assert sha256(RAW).hexdigest() == SHORT["calibration_sha256"]
    assert SOURCE["chart"] == e.m.wiring()[0]
    assert SHORT["strength"] == 9
    p6, a6 = calibration(6)
    p12, a12 = calibration(12)
    short, visibility = contrast(SHORT["panels"]["endpoint"]["ports"][:32], a6)
    gamma = 6 * short / (visibility * p6)
    assert abs(gamma - 0.428225478446) < 1e-11
    forecast = gamma * p12 * np.sqrt(1 - 11 * gamma / 144) / 12
    assert abs(forecast - 0.00565971216) < 1e-11
    saved = json.loads(SAVED.read_bytes())["ports"]
    held, vis12 = contrast(np.asarray(saved["9"]) / UNIT, a12)
    assert abs(held - forecast) < 3e-9
    assert abs(12 * held / (p12 * vis12) - gamma) < 3e-7
    assert abs(np.arcsin(np.sqrt(gamma) / 2) / 36 - 1 / 108) < 1e-12
    control, vis10 = contrast(np.asarray(saved["10"]) / UNIT, a12)
    assert abs(control - 0.00690009369) < 3e-9
    assert abs(12 * control / (p12 * vis10) - 4 * np.sin(10 / 27) ** 2) < 3e-7
    eps = 2.83e-6
    for sign in (-1, 1):
        g = (
            6
            * (short + sign * 3 * eps)
            / ((visibility - sign * eps) * (p6 - sign * 1.5 * eps))
        )
        assert 0.42803 < g < 0.42842
        value = g * (p12 + sign * 1.5 * eps) * np.sqrt(1 - 11 * g / 144) / 12
        assert 0.005657 < value < 0.005663
    assert 2 * 1.02 * eps < 6e-6
