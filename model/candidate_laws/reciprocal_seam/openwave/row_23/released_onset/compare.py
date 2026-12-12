"""Decode the terminal blank and both address records. Nothing is selected on a hit."""

from itertools import product
import json
import math

import numpy as np
from scipy.optimize import brentq

from . import prediction as p
from .controls import branch_checks


def area(y, rate, n=p.N):
    return np.exp(-rate * p.TIMES[: n + 1]) @ y[: n + 1]


def crossing(y, ref=1 / 64, n=p.N):
    half = area(y, ref, n) / 2
    root = brentq(lambda s: area(y, s, n) - half, 0.04, 0.12)
    return round(float(root), 9)


def read():
    path = p.HERE / "records.json"
    raw = json.loads(path.read_bytes())
    assert raw["manifest_sha256"] == p.MANIFEST
    assert raw["acquisition_sha256"] == p.digest(p.HERE / "acquire.py")
    assert raw["design_sha256"] == p.digest(p.HERE / "DESIGN.md")
    assert raw["source_sha256"] == p.digest(p.PAIR / "readings.json")
    assert len(raw["arms"]) == 12
    z = np.zeros((3, p.N + 1, 4), complex)
    for k, arm in enumerate(raw["arms"]):
        i, j = divmod(k, 4)
        assert arm["owners"] == [[1, 3], [10, 11], [25, 66]][i]
        assert arm["other_words"] == [j % 2, j // 2]
        r = np.array(arm["counts"]) / raw["divisions"]
        assert np.min(r) >= 0 and np.max(r) <= 1
        a, b, c, u, v = r.T
        np.testing.assert_allclose(b + c, 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(b + 2 * u, 1, atol=2e-12, rtol=0)
        np.testing.assert_allclose(c + 2 * v, 1, atol=2e-12, rtol=0)
        z[i, :, j] = (2 * a - 1) - 1j * (b - c)
    return z, np.array(raw["fields"]) / raw["divisions"]


def single(i, z):
    x = -z.imag
    y = np.column_stack([x, x.mean(axis=1)])
    values = np.array([area(y, s) for s in p.RATES])
    halves = [crossing(k) for k in y.T]
    bracket = p.spectrum(i)["half_interval"]
    assert bracket[0] < halves[0] < bracket[1]
    return dict(
        home=[1, 10, 25][i],
        slow=values[0].round(9).tolist(),
        relative=(values / values[0]).round(9).tolist(),
        half=halves,
        half_512=[crossing(k, n=512) for k in y.T],
        half_faster_reference=[crossing(k, 1 / 32) for k in y.T],
    )


def pole(s, w):
    return np.sin(w) / (2 * (np.cosh(s) - np.cos(w)))


def different_pair(i, j, obs, expected, fields):
    theta, _, mat, _ = p.calibrate()
    k = 3 - i - j
    others = sorted([k, j])
    jbit = 2 ** others.index(j)
    kbit = 3 - jbit
    old = [0, kbit]
    new = [jbit, 3]
    longitudinal = mat[i, i] + 2 * mat[i, k] * np.arange(2)
    shifted = longitudinal + 2 * mat[i, j]
    zeros = np.arccosh(
        np.cos((shifted - longitudinal) / 2) / np.cos((shifted + longitudinal) / 2)
    )

    # The receiver marks the shifted word by +i, then reads the moved port.
    def gain(z):
        # Column order is time, choice of third word. Discarding that
        # third word averages the probabilities at weight 1/2.
        return ((z[:, new] - z[:, old]).imag / 4).mean(axis=1)

    def line(s):
        return float(np.mean(pole(s, longitudinal) - pole(s, shifted)) / 4)

    predicted = gain(expected)
    actual = gain(obs)
    root = brentq(lambda s: area(predicted, s), 0.045, 0.095)
    principal = brentq(line, 0.045, 0.095)
    rates = [0.045, root - 0.0005, root + 0.0005, 0.095]
    model = np.array([area(predicted, s) for s in rates])
    readings = np.array([area(actual, s) for s in rates])
    leading = np.array([line(s) for s in rates])
    np.testing.assert_allclose(model, readings, atol=2e-6, rtol=0)
    assert readings[0] * readings[-1] < 0 and readings[1] * readings[2] < 0
    # Each ratio has identical detector, other spectator and delay.
    # V and any common receiver phase cancel before the branch is lifted.
    phase = np.unwrap(-np.angle(obs[:, new] / obs[:, old]), axis=0)
    pulse = np.r_[0, np.cumsum(fields[:-1, i, j])]
    required = 2 * theta / 3
    gap = abs(phase - required * pulse[:, None])
    assert np.max(gap) < 2e-6
    measured = abs(pulse) >= 0.01
    electrical = phase[measured] / pulse[measured, None]
    assert np.max(abs(electrical - required)) < 1e-7
    # Plant a 5% excess in the sender's relative phase, preserving receiver visibility.
    planted = obs[:, new] / obs[:, old] * np.exp(-0.05j * required * pulse[:, None])
    altered = np.unwrap(-np.angle(planted), axis=0)
    changed = altered[measured] / pulse[measured, None]
    assert np.max(abs(changed - 1.05 * required)) < 1e-7
    return dict(
        homes=[[1, 10, 25][x] for x in [j, i]],
        line_zero_conditional=zeros.round(9).tolist(),
        line_zero_unread=round(principal, 9),
        predicted_zero_unread=round(root, 9),
        measured_zero_unread=round(brentq(lambda s: area(actual, s), 0.045, 0.095), 9),
        rates=np.round(rates, 9).tolist(),
        gain=readings.round(9).tolist(),
        line_gain=leading.round(9).tolist(),
        line_signs_agree=bool(np.all(leading * readings > 0)),
        max_phase_residual=round(float(np.max(gap)), 12),
        resolved_count=int(electrical.size),
        electrical_interval=np.round(
            [np.min(electrical), np.max(electrical)], 11
        ).tolist(),
        planted_interval=np.round([np.min(changed), np.max(changed)], 11).tolist(),
        changed_conversion_max_residual=round(
            float(np.max(abs(altered - required * pulse[:, None]))), 8
        ),
    )


def report():
    obs, fields = read()
    estimates = np.array([p.contrasts(i) for i in range(3)])
    residual = abs(obs - estimates)
    assert np.max(residual) < 2e-6
    singles = [single(i, obs[i]) for i in range(3)]
    rows = [
        different_pair(i, j, obs[i], estimates[i], fields)
        for i, j in product(range(3), repeat=2)
        if i != j
    ]
    return p.preview() | dict(
        manifest_sha256=p.MANIFEST,
        native=branch_checks(),
        cross_design_sha256=p.digest(p.HERE / "CROSS_DESIGN.md"),
        records_sha256=p.digest(p.HERE / "records.json"),
        max_contrast_error=round(float(np.max(residual)), 12),
        max_held_error=round(float(np.max(residual[:, 270:])), 12),
        rates=p.RATES,
        label_order=["00", "10", "01", "11", "unread"],
        detectors=singles,
        transfers=rows,
        largest_slow_remainder=round(
            math.exp(-(p.N + 1) / 64) / (-math.expm1(-1 / 64)), 11
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print(json.dumps(report(), indent=2))
