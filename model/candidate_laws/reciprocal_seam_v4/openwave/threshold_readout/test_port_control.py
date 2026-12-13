"""Check the mixture certificates against direct pair sums and the recorded port."""

import json
from pathlib import Path

import numpy as np

from . import port_control as c
from ...runner import check


def test_replay():
    d = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    check(c.read(), d)
    x, y = d["passive_controls"]
    assert x[0] < x[1] < 0 and y[0] < 0 < y[1]


def test_passive_extremes_and_pair_sum():
    m = c.m
    chart = m.d.wiring(False)
    theta, r, residue, _, _ = c.coefficients(chart)
    p = 1 + np.sin(theta)
    p /= p.sum()
    raw = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert np.max(abs(r @ p - [t["observed"] for t in raw["trials"]])) < 4e-6
    for trial, row in zip(raw["trials"], r, strict=True):
        prefix = np.cumsum(row) / np.arange(1, 16)
        assert max(prefix[:14]) < -0.03 if trial["period"] == 440 else prefix[5] > 59
        assert abs(prefix[-1]) < 1e-10
        freq = 2 * np.pi / trial["period"]
        for n in range(1, 16):
            pairs = [(i, j) for i in range(n) for j in range(n, 15)]
            total = 0
            for i, j in pairs:
                w = theta[j] - theta[i]
                total -= residue[i, j] * np.sin(w) / (np.cos(freq) - np.cos(w)) / n
            assert abs(total - prefix[n - 1]) < 1e-10
