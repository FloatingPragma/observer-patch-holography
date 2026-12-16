"""Independent checks of the local handoff and of the angular experiment."""

from itertools import product
import json
from math import cos, pi, sin, hypot

import numpy as np

from . import four_taps as t


def test_mask_is_local_and_needs_four():
    # No tap name is sent to a central controller. Each transmitter uses
    # its own ± bit, multiplied by its own prearranged mask.
    strings = list(product((1, -1), repeat=4))
    for p in (-1, 1):
        masks = [x for x in strings if np.prod(x) == p]
        for bits in strings:
            counts = np.array([np.array(x) * bits for x in masks])
            assert len(np.unique(counts, axis=0)) == 8
            assert np.all(np.prod(counts, axis=1) == p * np.prod(bits))
            for omit in range(4):
                assert len(np.unique(np.delete(counts, omit, axis=1), axis=0)) == 8


def test_replay_and_contact_calibration():
    g = pi / 4
    w = hypot(g, 8 / 108)
    p = (g * sin(w) / w) ** 2
    k = (p * (1 - p)) ** 2 / 8
    db = json.loads(t.OUT.read_text())
    rows, base, change = t.response()
    expected = np.zeros_like(change)
    expected[-1, 1:3] = (-k, k)
    np.testing.assert_allclose(change, expected, rtol=0, atol=2e-14)
    for raw, new in zip(db["calibration"], rows, strict=True):
        np.testing.assert_allclose(raw["rates"], new["rates"], atol=1e-13, rtol=0)
        assert min(np.ravel(raw["rates"])) >= 0
        assert raw["colours"] == new["colours"]
    np.testing.assert_allclose(np.sum(base, axis=1), 1, rtol=0, atol=3e-14)
    assert db["archive_sha256"] == t.f.pk.c.waves.step.DIGEST


def test_source_strength_and_direction_without_decoder():
    db = json.loads(t.OUT.read_text())
    cal = t.response()
    for trial in db["tests"]:
        r, axis, shift = map(trial.get, ("radius", "cosine", "shift"))
        raw = t.run(r, axis, shift)
        idx, g = t.rim.solo.d.source(1 / 80, ((shift, 1),))
        x = t.rim.solo.packet(idx, g, 360)
        bank = t.rim.solo.measure(x)
        energy = t.rim.solo.decode(bank, 0.5)[1]
        # No stop assignment or angular integral in the prediction.
        predicted = (
            cal[2][3, 2] * bank["blank"] ** 2 * axis * energy / (32 * (r * t.N) ** 2)
        )
        for b in trial, raw:
            np.testing.assert_allclose(
                b["home_rates"][:3], cal[1][:3, 2], atol=3e-14, rtol=0
            )
            if r < 1 / 16:
                assert abs(b["fourth_mean_shift"] / predicted - 1) > 0.5
                continue
            assert abs(b["home_rates"][3] - cal[1][-1, 2] - predicted) < 3e-14
            assert abs(b["fourth_mean_shift"] - predicted) < 1e-16
    ctrl = db["controls"]
    v = t.run(1 / 8, 1, 6)["parity"]
    assert abs(ctrl["wrong_mix"]["parity"] / v - 80 / 81) < 1e-11
    assert abs(ctrl["changed_dates"]["parity"] / v - 1) < 1e-11
    assert abs(ctrl["changed_delay"]["parity"] / v - 4) < 1e-11


def test_unbinned_direction_and_direct_sign_launch():
    # Independent polar and azimuthal integration per occupied bin. Use
    # the two-copy mean conditional on their hidden sign, no inferred E.
    azimuth = np.arange(16) * pi / 8
    c = cos(0.81)
    r = 1 / 8
    src = t.rim.sky.sky.signs
    idx, g = src.shape(1 / 80, t.N, 6 / t.N)
    stops = np.arange(idx.min() - 1, idx.max() + 2)
    s = 1 / 8 + stops / t.N
    _, mean = src.launch(idx, g, stops, src.blank())
    for m, expected in zip(t.DATES, t.slots(6, r, c)[1], strict=True):
        mu = (s[:, None] - m + np.array([-1, 1]) / (2 * t.N * np.sqrt(3))) / r
        proj = c * mu[:, :, None] + sin(0.81) * np.sqrt(
            1 - mu[:, :, None] ** 2
        ) * np.cos(azimuth)
        density = 2 * abs(proj)
        signed = (density * np.sign(proj)).mean(axis=(1, 2))
        assert abs(signed @ (mean**2) / (2 * t.N * r) - expected) < 1e-15


def test_unmasked_taps_and_indistinguishable_loads():
    db = json.loads(t.OUT.read_text())
    base, gain = t.response()[1:]
    products = np.array([r["parity"] for r in db["calibration"]])
    for j in db["direct_taps"]:
        row = t.local_bits(0, j["stop"])
        p = np.array(row["pair"])
        np.testing.assert_allclose(j["pair"], p, atol=1e-14, rtol=0)
        assert abs(j["direct_home"] - row["direct_home"]) < 1e-14
        for k in (1, 2):
            np.testing.assert_allclose(p.sum(axis=k), 0.5, rtol=0, atol=1e-13)
        c = t.rim.sky.signs(0)[1][row["stop"]]
        np.testing.assert_allclose(
            row["four"], (1 + products * c) / 16, atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(j["four"], row["four"], atol=1e-14, rtol=0)
        assert abs(row["direct_home"] - base[-1, 2] - c * gain[-1, 2]) < 1e-14
        # With independent hidden signs the four reports lose their contrast.
        np.testing.assert_allclose(p.mean(axis=0), 0.25, rtol=0, atol=1e-14)
    a, b = t.load_control()
    for calc, stored in zip((a, b), db["loads"], strict=True):
        for key in calc:
            np.testing.assert_allclose(calc[key], stored[key], rtol=1e-10, atol=1e-15)
    assert abs(a["home_difference"] / b["home_difference"] - 1) < 1e-11
    assert abs(2 * a["weighted_mean"] / b["weighted_mean"] - 1) < 1e-11
    assert abs(a["blank"] - 2 * b["blank"]) < 1e-11
