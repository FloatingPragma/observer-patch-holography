"""Use single-sector amplitudes independently of the signed analyzer."""

import json
from math import atan2, sqrt

import numpy as np

from . import compare as c


def test_raw_detector():
    # Direct application of a succession of two-seat amplitudes.
    def pulse(v, k):
        v = v.copy()
        v[k : k + 2] = 0.5 * ((1 - 1j) * v[k : k + 2] + (1 + 1j) * v[k : k + 2][::-1])
        return v

    for name, expect in zip(c.balls.WORDS, (19 / 32, 0.75, 0.875), strict=True):
        v = np.array([1.0, 0.0, 0.0], complex)
        for digit in name:
            v = pulse(v, int(digit))
        h = float(np.vdot(v, v[[1, 0, 2]]).real)
        assert abs(h - expect) < 1e-15
        for sign in (-1, 1):
            m = c.channel(name, "A", False, sign)
            ans = np.array([h, 1j * sign]) / sqrt(2)
            assert abs(m - np.outer(ans, ans.conj())).max() < 1e-13
            assert abs(c.read(m, "Y")[int(sign < 0)] - (0.5 + h / (1 + h * h))) < 1e-13


def test_replay_and_controls():
    raw = c.run()
    assert json.loads(json.dumps(raw)) == json.loads(
        (c.HERE / "readings.json").read_text()
    )
    idle, left, right, both, weak, mark, *_ = raw["rows"]
    assert abs(left["turn_deg"] + right["turn_deg"]) < 1e-10
    assert abs(left["rate"] - 0.96) < 1e-13
    assert abs(left["opposite_correct"] - 0.98) < 1e-12
    assert mark["turn_deg"] is None and abs(mark["opposite_correct"] - 0.5) < 1e-12
    assert abs(idle["rate"] - both["rate"]) < 1e-13
    assert (
        both["arrival_per_primary"]
        < left["arrival_per_primary"]
        < idle["arrival_per_primary"]
    )
    assert weak["rate"] > left["rate"] and weak["turn_deg"] < 0
    assert all(row["D_phase"][0] == row["D_phase"][-1] for row in raw["rows"])


def test_linear_response():
    for h in (19 / 32, 0.75, 0.875):
        for u in (0.01, 0.001, 0.0001):
            _, y, z, k = c.forecast(h, "A", u)
            assert 1 - k <= u * u
            assert abs(atan2(z, y) / u + (1 - h * h) / 2) < u
            assert abs((1 - k) / (u * u) - (1 - h * h) ** 2 / 8) < u


def test_fixed_contact_counts():
    h0, h1, h2 = [c.balls.echo(w)[0] for w in ("0011", "1010", "0101")]
    assert np.max(abs(np.array([h0, h1, h2]) - [1, 0.75, 0.9375])) < 1e-13
    assert (
        abs(c.channel("1010", "A", False) - c.channel("01", "A", False)).max() < 1e-13
    )
    assert abs(c.channel("0011", "A", False) - c.channel("01", "", False)).max() < 1e-13
