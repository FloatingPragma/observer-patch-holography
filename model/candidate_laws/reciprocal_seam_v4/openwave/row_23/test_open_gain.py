"""Absolute rate margins, analytic last-contact comparison and timing control."""

import json
from pathlib import Path
import numpy as np
from . import open_gain as o

REC = json.loads(o.OUT.read_bytes())
R = np.array(REC["per_bin"]) / REC["unit"]


def test_replay_and_scale():
    replay = o.read()
    for name in ("per_bin", "calibrated", "marked_booked"):
        assert abs(np.array(replay.pop(name)) - REC[name]).max() <= 3
    assert replay == {k: REC[k] for k in replay}
    raw = json.loads(Path(o.m.c.h.m.__file__).with_suffix(".json").read_bytes())
    a, b, c, d = np.array(raw["ports"]["terminal_L"][:2]).T / raw["unit"]
    z = a - b + 1j * (d - c)
    observed = np.angle(z[1] / z[0])
    assert abs(observed + 4 * np.pi / o.LENGTH) < 0.000004
    assert (
        abs(
            np.exp(2j * np.pi / o.LENGTH * np.outer(o.BINS, np.arange(o.LENGTH))).sum(
                1
            )[1:]
        ).max()
        < 1e-11
    )


def test_unrestricted_composition():
    g = np.pi / 4
    delta = -np.array([9, 1]) / 108
    h = np.hypot(g, delta / 2)
    beta = 1j * np.exp(-1j * (g + delta / 2)) * g * np.sin(h) / h
    cal = np.array(REC["calibrated"]) / REC["unit"]
    expect = np.array(
        [
            np.ones(2),
            abs(beta) ** 2,
            abs(1 + beta) ** 2 / 4,
            abs(1 - 1j * beta) ** 2 / 4,
        ]
    ).T
    assert abs(cal - expect).max() < 1e-12
    assert abs(R[:, :, :4] - R[:, :, :1] * cal).max() < 1e-12
    assert (R[:, :, 4] / R[:, :, 0]).max() < 0.28
    b, n, a, c = R.sum(1)[:, :4].T
    gain = n / b
    projection = (4 * (a + 1j * c) - (1 + 1j) * (b + n)) / (2 * b)
    f = R[:, 0, 0] / b
    assert b.min() > 2.8e-5
    assert gain[3] - gain[2] > 1.9e-5
    assert (f * (1 - f) * abs(beta[0] - beta[1]) ** 2).min() > 7e-5
    assert (gain - abs(projection) ** 2).min() > 7e-5
    assert np.ptp(b) > 0.0004
