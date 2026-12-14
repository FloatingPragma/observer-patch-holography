"""A separate local replay, robust interval calibration and coherent holds."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
from mpmath.ctx_iv import MPIntervalContext
from scipy.linalg import expm

from . import third_route as t
from ...runner import check

DOC = json.loads(t.OUT.read_bytes())
Y = np.array(DOC["reports"]) / DOC["unit"]


def test_records():
    check(t.read(), DOC)
    assert np.all(Y[1] > 0.33) and np.all(Y[2] == 0)
    assert np.max(abs(Y[3] / Y[0] - DOC["calibration"]["three_exchanges"])) < 1e-10


def test_opening_interval():
    iv = MPIntervalContext()
    iv.dps = 30
    e = iv.mpf(["-1e-8", "1e-8"])
    record = json.loads(Path(t.m.__file__).with_suffix(".json").read_bytes())
    a, b, _ = record["reports"]["first"]
    p = (iv.mpf(b) / record["unit"] + e) / (iv.mpf(a) / record["unit"] + e)

    def rate(c, k):
        g = iv.pi / 4
        h = iv.sqrt(g**2 + (k * c / 2) ** 2)
        return (g * iv.sin(h) / h) ** 2

    lo, hi = iv.mpf(".00925"), iv.mpf(".00927")
    assert rate(lo, 9) > p > rate(hi, 9)
    for k, row, lower, upper in [
        (3, 3, ".1249308", ".1249312"),
        (9, 5, ".1248636", ".1248643"),
    ]:
        for c in (lo, hi):
            assert iv.mpf(lower) < rate(c, 1) * rate(c, k) * rate(c, 8) < iv.mpf(upper)
        for u, v in zip(Y[0], Y[row], strict=True):
            assert iv.mpf(lower) < (float(v) + e) / (float(u) + e) < iv.mpf(upper)


def test_three_local_exchanges():
    # Construct all sharp crossing channels on the three end sites only.
    # Entries specify q7,q8,q9. Link 7 reads −q8−q9, link 8 reads −q9.
    for initial, goal in [(0, -3), (-3, 0)]:
        a = np.pi / 4
        for scale, row in [(1, 3), (3, 5)]:
            amp = 1
            label = [goal, 1, initial]
            jumps = []
            for j in (1, 0, 1):
                field = -sum(label[j + 1 :])
                label[j], label[j + 1] = label[j + 1], label[j]
                after = -sum(label[j + 1 :])
                jumps.append(abs(after**2 - field**2))
                m = (
                    a * np.array([[1, -1], [-1, 1]])
                    + np.diag([field**2, after**2]) * (scale if j == 0 else 1) / 108
                )
                amp *= expm(-1j * m)[1, 0]
            assert label == [initial, 1, goal]
            assert jumps == ([1, 3, 8] if initial == 0 else [8, 3, 1])
            assert np.max(abs(Y[row] - Y[0] * abs(amp) ** 2)) < 1e-11


def test_phase_and_mark():
    marked = Y[3] + Y[4]
    real = (Y[6] - Y[7]) / 2
    imag = (Y[8] - Y[9]) / 2
    assert np.max(abs((Y[6] + Y[7]) / 2 - marked)) < 2e-11
    assert np.max(abs(Y[10] - marked - real / 2 - sqrt(3) * imag / 2)) < 2e-11
    assert np.min(abs(Y[10] - marked)) > 0.00007
    assert np.all(real * real + imag * imag <= 4 * Y[3] * Y[4])


def test_held_colour_frequency():
    p = json.loads(Path(t.m.c.__file__).with_suffix(".json").read_bytes())
    a = np.array(DOC["sign_rates_1e9"]) / 1e9
    z = (a[:, :, :, 0] - a[:, :, :, 1]) @ np.array([1, 1j])
    assert min(abs(z.flatten())) > 0.007
    assert np.max(abs(z[:, 0].imag)) < 2e-9
    angle = -np.angle(z[:, 1:] / z[:, :1])
    assert abs(angle[0, 0] + 0.00132991629) < 1e-6
    assert 0.000045 < angle[1, 0] < 0.000047
    assert -0.000089 < angle[1, 1] < -0.000086
    bias = np.array([1, 4, 4]) * (-0.0001 / 3)
    assert max(abs(angle[:, 1] - angle[:, 0] - bias)) < 1e-6
    for j, table in enumerate(p["positive"]["lines"]):
        rates = np.array(table["signs"]).sum(axis=2) / p["unit"]
        d = (rates[:, :, 0] - rates[:, :, 1]) @ np.array([1, 1j])
        assert min(abs(d)) > 0.0026
        direct = -np.angle(d[1] / d[0])
        assert abs(angle[0, 0] - direct - angle[j + 1, 0]) < 1e-6
    # At absolute raw rate error 1e-9, old split signs cost twice as much.
    assert (
        2 * np.arcsin(4 * np.sqrt(2) * 1e-9 / 0.0026)
        + 4 * np.arcsin(2 * np.sqrt(2) * 1e-9 / 0.007)
        < 6e-6
    )
