"""Independent count, gain, held-tap and exact four-mark checks."""

from fractions import Fraction
from itertools import combinations

import numpy as np
import pytest

from . import rail_elapsed as app
from .test_motion import same, saved


def test_repeat():
    out = app.make()
    same(out, saved("rail_elapsed"))
    assert out["failure_upper"] < 0.000144
    for p in out["panels"].values():
        assert p["spans"]["candidates"] == 1024
        assert p["strides"]["candidates"] == 86360
        assert p["strides"]["max_holdout_fraction"] < 0.30
        assert p["reset"]["5"]["min_wrong_fraction"] > 4.84
        assert p["reset"]["6"]["max_held_fraction"] < 0.127


def test_optical_marks_by_rational_intervals():
    n = app.N
    # Enclose each rate in a slightly wider integer-count interval.
    e = 36240
    assert e / n > app.EPS

    def ratio(a, b, c, d):
        return Fraction((a - e) * (b - e), (c + e) * (d + e)), Fraction(
            (a + e) * (b + e), (c - e) * (d - e)
        )

    for h in "PQ":
        direct = [
            round(n * t[0]) for t in saved("rail_motion")["panels"][h]["probabilities"]
        ]
        cal = saved("rail_lags")["panels"][h][0]
        obs = ratio(direct[6], direct[6], direct[9], direct[3])
        kept = []
        for i, j, k in combinations(range(1, 11), 3):
            r = ratio(cal[j], cal[k - i], cal[k], cal[j - i])
            if max(obs[0], r[0]) <= min(obs[1], r[1]):
                kept.append((i, j, k))
        assert kept == [(3, 6, 9)]


def test_blind_gains_resets_and_false_held_tap():
    lag = np.array(saved("rail_lags")["panels"]["P"]) / app.N
    rows = np.arange(1, 11)[::-1]
    taps = [0, 1, 4, 2]
    cal = lag[0, np.arange(11)[:, None] + taps]
    raw = lag[rows][:, taps]
    gain = np.array([(-1) ** int(i) * (i + 2) / 4 for i in rows])
    scaled = raw * gain[:, None] + rows[:, None] / 17
    err = np.abs(gain) * app.EPS
    _, ids, polarity = app.packets(cal, scaled, np.arange(11), err)
    assert np.array_equal(ids, rows)
    assert np.array_equal(polarity, np.sign(gain))
    with pytest.raises(ValueError, match="contrast"):
        app.packets(cal, np.ones_like(raw), np.arange(11))
    scaled[0, -1] += 0.04
    with pytest.raises(AssertionError):
        app.packets(cal, scaled, np.arange(11), err)


def test_reverse_three_gaps_with_hidden_gains():
    p = np.array(saved("rail_lags")["panels"]["Q"][0]) / app.N
    t = np.array([0, 2, 6, 9])
    x = p[abs(t[:, None] - t)]
    y = x[::-1, ::-1]
    u, v = np.log(y[0, 1:3] / x[0, 1:3])
    gains = np.exp(np.array([u + v, u - v, v - u, -u - v]) / 2)
    mask = np.triu_indices(4, 1)
    np.testing.assert_allclose((x * np.outer(gains, gains))[mask], y[mask])
    assert not np.allclose(x[mask], y[mask])
