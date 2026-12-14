"""Verify the local bills, their support and a matched freely travelling control."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import travelling_price as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_every_electric_position():
    check(m.read(), DATA)
    assert m.kick.guide.wiring()[0]["holders"][m.CENTRE] == 4925
    for f in (-1, 0):
        fields = np.array(m.kick.guide.fields(f))
        sharp = fields + 3 * (np.arange(m.N - 1) < m.SITES[:, None])
        cost = sharp**2
        base = f**2 + (3 + f) ** 2
        diff = cost[:, 72:128].reshape(m.N, 28, 2).sum(2) - base
        x = np.arange(73, 128, 2)
        assert np.array_equal(diff, (m.SITES[:, None] == x) * (6 * f + 9))
        assert np.array_equal(
            cost.sum(1), 28 * base + (6 * f + 9) * m.ODD + 9 * m.DISTANCE
        )
        # A two-link shift cancels the price but leaves a signed first moment.
        moment = cost @ np.arange(m.N - 1)
        delta = moment[74:129] - moment[72:127]
        assert np.all(delta[::2] == -(6 * f + 9))
        assert np.all(delta[1::2] == 6 * f + 9)


def test_exchange_signs_and_uniform_blank():
    """Compare direct full exchanges. Also forget one rank on a stopped copy."""
    rng = np.random.default_rng(2941)
    chart, _ = m.kick.guide.wiring()
    v = rng.normal(size=(m.N, m.N)) + 1j * rng.normal(size=(m.N, m.N))
    np.fill_diagonal(v, 0)
    v /= np.linalg.norm(v)
    for f in (-1, 0):
        device = m.kick.guide.Guide(chart["layers"], f)
        w = m.lower(v)
        for layer in device.layers:
            e = np.array(layer)
            out = m.reading(v, w, f, device.g, e)
            expected = 0
            for j in e:
                swapped = m.SITES.copy()
                swapped[j], swapped[j + 1] = j + 1, j
                difference = v - v[np.ix_(swapped, swapped)]
                expected += device.g * np.sum(abs(difference) ** 2) / 2
            assert abs(expected - out[2] - out[8]) < 1e-12
            # One column of the traveling mixture is a coherent L wave.
            r = rng.normal(size=m.N) + 1j * rng.normal(size=m.N)
            r /= np.linalg.norm(r)
            u = m.SEPARATE * r[:, None] / np.sqrt(m.N - 1)
            m.kick.step(u, device, e)
            m.blank_step(r[:, None], device, e)
            reference = m.SEPARATE * r[:, None] / np.sqrt(m.N - 1)
            assert np.linalg.norm(u - reference) < 1e-12
            assert m.reading(u, m.lower(u), f, device.g, e)[8] < 1e-24


def test_calibrated_exchange_and_location():
    assert DATA["starts"] == list(range(0, 60, 5)) + [600]
    err = 1e-5
    for row in DATA["trials"]:
        a, b, c = np.array(row["first_matching"])
        assert abs((a - b).sum()) < 3e-12
        assert b[0] - a[0] > 0.000398 and abs(a[2] - b[2]) < 2e-12
        assert (c - a).sum() > 0.000478
        prices = row["first_count_prices"]
        assert prices[1] - prices[4] > 0.517
        d = np.array(row["means"]).T
        total = d[:3].sum(0) + d[8]
        blank = d[4:7].sum(0)
        free = slice(0, 12)
        assert np.min((total - blank)[free]) > 0.117
        assert d[3, 11] - d[7, 11] > 0.0059
        assert np.max(abs(d[8, -1] - d[8, 0])) < 0.0017
        inside = d[0] + d[2] + d[9]
        fixed = d[10] + d[12]
        assert ((inside - 3 * err) / (total + 4 * err))[free].min() > 0.964
        assert ((fixed + 2 * err) / (total - 4 * err))[free].max() < 0.289
        assert ((d[9] - err) / (d[8] + err))[free].min() > 0.956
        assert ((d[10] + err) / (d[8] - err))[free].max() < 0.293
        assert (d[9, -1] + err) / (d[8, -1] - err) < 0.092
        assert (inside[-1] + d[1, -1] + 4 * err) / (total[-1] - 4 * err) < 0.593


def test_right_signal_and_normalization_control():
    means = np.array([row["means"] for row in DATA["trials"]])
    right, neutral = means[:, 11, 11], means[:, 11, 8]
    contrast = right[::2] - right[1::2]
    assert max(contrast[::2]) < -3.7e-6
    assert min(contrast[1::2]) > 1e-5
    # Merely normalizing to the total neutral price reverses one sign.
    share = right / neutral
    assert share[0] - share[1] > 3.5e-6
