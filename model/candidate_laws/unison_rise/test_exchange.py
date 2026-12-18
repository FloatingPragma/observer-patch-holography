"""Counterfactual silence, independent signs, radius readings and finite policy."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import ball, exchange, finite, receive


def data(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


def test_controls_and_receipts():
    a = data(exchange)
    for name in ("duplex", "pair"):
        x = a[name]
        assert len(x["sent"]) == len(x["detected"]) == 8
        assert [[n + 4, j, s] for n, j, s in x["sent"]] == x["detected"]
        assert set(s for _, _, s in x["sent"]) == {-1, 1}
        fresh = exchange.run(name, 8)
        assert fresh["receipts"] == x["receipts"]
    for k, row in enumerate(a["controls"]):
        assert row["lab_sha256"] == a["pair"]["lab_sha256"]
        for key in ("sent", "detected"):
            assert row[key] == a["pair"][key][:k]
        assert exchange.run("pair", k)["receipts"] == row["receipts"]


def test_wrong_sign_rejected():
    log, tape, _, _, lab = receive.load("pair")
    local = exchange.replay(log, tape, lab)
    n = local[0]["sent"][0][0]
    lab[n - 1, 0, 1] ^= 1
    with pytest.raises(ValueError, match="transmitted"):
        exchange.replay(log, tape, lab)
    i, sign = local[0]["received"][1]
    local[0]["received"][1] = (i, -sign)
    with pytest.raises(ValueError, match="receipt"):
        ball.ordered(local)


def test_origin_change():
    # Generate event labels from two local stamps around one prompt reflection.
    for D in (0.1, 0.3):
        u = np.linspace(0.5, 2.5, 15)
        a, b = ball.time(u - D), ball.time(u + D)
        t, x = ball.shift((a + b) / 2, (b - a) / 2, D)
        np.testing.assert_allclose(x, 0, atol=2e-14)
        np.testing.assert_allclose(t, ball.time(u), atol=2e-14)
    with pytest.raises(ValueError):
        ball.shift(4.0, 0.0, 1.0)


def test_reconstruction_and_calibration_control():
    for name in ("duplex", "pair"):
        r = ball.build(name)
        assert r["receipts"] == data(ball)[name]["receipts"]
        assert max(i["bonferroni4"] for i in r["constant_y"]) < 1e-6
        for tag, m in r["readers"].items():
            first = m["comparisons"]["first_round"]
            assert first["held_legs"] == 6
            assert first["held_leg_rms"] < 0.05 < first["constant_leg_rms"]
            assert 0.92 < min(q[-1] for q in m["survey_radius"]) < 0.93
            if tag == "separate":
                assert first["held_partner_radius_rms"] < 0.002
                assert m["comparisons"]["midpoint"]["held_leg_rms"] > 0.02
        if name == "duplex":
            assert abs(r["bulk"]["channels"]["forward"]["ratio"][0] - 1) < 0.01
            assert (
                abs(
                    r["readers"]["own"]["comparisons"]["prior_crest"]["angle"] - 0.23207
                )
                < 0.0001
            )
            assert r["port"] > 0.29


def test_finite_exchange():
    assert finite.budget()["total"] < 1.82e-12
    for name in exchange.CONFIG:
        row = finite.check(name)
        assert row["receipts"] == data(finite)["records"][name]["receipts"]
        assert min(x["minimum_margin"] for x in row["detectors"]) > 5800


def test_every_public_seal_and_single_tamper():
    from . import consensus, causal

    record = data(consensus)
    assert consensus.audit("duplex") == record["duplex"]
    assert sum(record["duplex"]["seal_histogram"].values()) == 1280
    log, _, _, receipts, _ = receive.load("pair")
    d = causal.distances(log["neighbors"])
    with np.load(receive.ROOT / "pair" / "lab.npz", allow_pickle=False) as f:
        book = dict(f)
    book["local_root"][3, 9] ^= 1
    with pytest.raises(ValueError, match="sealed"):
        consensus.seals(d, log["passes"], receipts["home"]["active_sha256"], book)
