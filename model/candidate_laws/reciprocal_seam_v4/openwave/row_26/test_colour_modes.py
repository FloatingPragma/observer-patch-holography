"""Check the quotient, unidentified preparations, held modes and early sign ratio."""

import json

import numpy as np
import pytest
import sympy as sy

from . import colour_modes as c


def test_common_kernel_and_exact_spectrum():
    k, h = c.e.group(12, "CD")
    assert c.e.positive(k) == c.e.positive(k + h) == 3
    assert k.col_join(h).rank() == 3
    d = sy.Symbol("d")
    assert (
        ((k + (d + sy.Rational(1, 3)) * h)[:3, :3]).det().expand()
        == (945 * d**2 - 7440 * d + 6488) / 4194304
    )
    assert 0.1454 < c.SLOW < 0.1455 and 1.0012 < c.FAST < 1.0013
    for x in (-1 / 6, 1 / 6):
        assert 0.124 < c.SLOW * (1 - c.FAST * x) / (c.FAST * (1 - c.SLOW * x)) < 0.166


def test_two_blind_panels_and_one_held_pair():
    receipt = json.loads(c.OUT.read_text())
    direct = c.report()
    assert receipt["manifest_sha256"] == direct["manifest_sha256"]
    probes = np.array(receipt["mode_real"]) + 1j * np.array(receipt["mode_imag"])
    np.testing.assert_allclose(np.linalg.norm(probes, axis=1), 1, atol=1e-13, rtol=0)
    p, g, _ = c.recover(*map(np.array, receipt["calibration"]))
    np.testing.assert_allclose(p, [1 / 6, 1 / 2], atol=1e-13, rtol=0)
    assert abs(g[0] - 9 / 7) < 1e-12
    assert min(np.linalg.eigvalsh(c.form(receipt["calibration"][0]))) > 0.0125
    assert max(g) < 1.29 and np.ptp(g) > 0.367
    for key, row in receipt["comparisons"].items():
        z = direct["comparisons"][key]
        np.testing.assert_allclose(row["readings"], z["readings"], atol=1e-13, rtol=0)
        rate = row["known_for_check"]
        if key != "slow_loss":
            np.testing.assert_allclose(
                row["readings"],
                c.scores(rate, 0.8, c.adapter(), probes),
                atol=1e-13,
                rtol=0,
            )
        y = c.infer(
            p[0], np.array(receipt["baseline"]), row["readings"][0], row["readings"][2]
        )
        assert abs(y["initial_odd"] - rate) < 1e-12
        error = abs(y["slow_forecast"] - row["readings"][1])
        assert error > 0.023 if key == "slow_loss" else error < 1e-12


def test_minimal_known_launches():
    k, h = c.e.group(12, "CD")
    d = sy.Symbol("d")
    panel = 1536 * (k + (d + sy.Rational(1, 3)) * h)
    assert panel[0, 0] == 624 - 30 * d and panel[3, 3] == 380 - 93 * d
    assert panel[2, 2] == 212 - 45 * d
    a, b, q, r, _ = json.loads(c.OUT.read_text())["sharp_held"]
    p = c.two_launches(a, r)
    assert abs(p - 5 / 12) < 1e-13
    d = p - 1 / 3
    assert abs(b / a - 0.5) < 1e-13
    assert abs(q / a - (212 - 45 * d) / (624 - 30 * d)) < 1e-13


def test_unknown_mixing_and_reversed_order():
    rng = np.random.default_rng(449)
    for p, q in ((0.23, 0.32), (0.475, 0.29), (0.4, 0.42)):
        t = rng.normal(size=(5, 3)) + 1j * rng.normal(size=(5, 3))
        t /= np.linalg.norm(t)
        first = c.scores(p, 0.41, t, c.PROBES)
        last = c.scores(q, 0.76, t, c.PROBES)
        est, g, v = c.recover(first, last)
        np.testing.assert_allclose(est, [p, q], atol=5e-12, rtol=0)
        assert abs(g[0] - 0.76 / 0.41) < 1e-11
        held = c.scores(1 / 3, 0.28, t, v)
        pred = c.infer(est[0], c.scores(p, 0.41, t, v), held[0], held[2])
        assert abs(pred["initial_odd"] - 1 / 3) < 1e-11
        with pytest.raises(ValueError, match="unresolved"):
            c.recover(first, 0.7 * first)


def test_early_ratio_from_independent_colour_propagation():
    r = c.e.r
    arms = c.e.f.arms()
    launch = (arms[:, :5] + arms[:, 5:]) / np.sqrt(2)
    before = r.read(r.step(launch, 1, 3), site=3)
    after = r.read(r.step(launch, 1, 5), site=7)
    for p in (1 / 6, 1 / 3, 5 / 12, 1 / 2):
        d, h = (np.einsum("aij,ij->a", row, r.operator(p)) for row in (before, after))
        np.testing.assert_allclose(d, [0, 0, 0.25, 0.25, 0], atol=1e-14, rtol=0)
        np.testing.assert_allclose(h, (1 + 3 * p) * d / 8, atol=1e-14, rtol=0)
