"""Counterfactual silence, independent signs, radius readings and finite policy."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from ..chime import sphere
from ..unison import versions
from . import ball, exchange, finite, panel, phase, receive


def data(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


def compare_lab(fresh, archived, probabilities):
    # The seeded binomial sampler can exchange successes and failures when
    # implementations round a half probability to opposite sides of 1/2.
    assert fresh.shape == archived.shape and fresh.dtype == archived.dtype
    np.testing.assert_array_equal(fresh[:, :, :14], archived[:, :, :14])
    a, b = fresh[:, :, 14], archived[:, :, 14]
    changed = np.any(a != b, axis=0)
    assert not changed[len(probabilities):].any()
    indices = np.flatnonzero(changed)
    assert np.all(abs(probabilities[indices] - 0.5) < 1e-13)
    np.testing.assert_array_equal(a[:, indices], phase.COPIES - b[:, indices])


def control_receipts(log, tape, book, lab, limit):
    # Pair's eight shorter controls share its laboratory draws. Replay its
    # exact count column after independently checking the fresh draws.
    tape = dict(tape, lab=lab)
    flags = log["stop_flags"]
    replay = versions.Versions(log, flags[0], book["hand"])
    codes = sphere._codes(log).reshape(len(log["faces"]), log["passes"], 3)
    for t in range(log["passes"]):
        replay.repair(
            codes[:, t],
            *(tape[key][t] for key in ("lo", "hi", "rate", "close")),
            flags[t + 1],
            lab[t],
        )
    return exchange.report(log, tape, replay.finish(), limit)["receipts"]


def check_outcomes(fresh, saved):
    for key in ("passes", "loads", "limit"):
        assert fresh[key] == saved[key]
    for key in ("sent", "detected"):
        assert list(map(list, fresh[key])) == saved[key]
    for x, y in zip(fresh["stations"], saved["stations"], strict=True):
        assert x["home"] == y["home"]
        np.testing.assert_allclose(x["residual"], y["residual"], atol=1e-12, rtol=0.)


def test_controls_and_receipts():
    a = data(exchange)
    probabilities = np.tile(panel.probabilities(), 2)
    for name in ("duplex", "pair"):
        x = a[name]
        assert len(x["sent"]) == len(x["detected"]) == 8
        assert [[n + 4, j, s] for n, j, s in x["sent"]] == x["detected"]
        assert set(s for _, _, s in x["sent"]) == {-1, 1}
        _, tape, _, receipts, lab = receive.load(name)
        assert [receipts["home"], receipts["relay"]] == x["receipts"]
        assert sha256(lab.tobytes()).hexdigest() == x["lab_sha256"]
        log, fresh, book = exchange.simulate(name)
        compare_lab(fresh["lab"], lab, probabilities)
        for key in ("lo", "hi", "rate", "close"):
            np.testing.assert_allclose(fresh[key], tape[key], atol=1e-12, rtol=0.)
        check_outcomes(exchange.report(log, fresh, book, 8), x)
        if name == "pair":
            pair_lab = lab
            fresh_pair_lab = fresh["lab"]
    for k, row in enumerate(a["controls"]):
        assert row["lab_sha256"] == a["pair"]["lab_sha256"]
        for key in ("sent", "detected"):
            assert row[key] == a["pair"][key][:k]
        log, fresh, book = exchange.simulate("pair", ((k + 1) // 2, k // 2))
        np.testing.assert_array_equal(fresh["lab"], fresh_pair_lab)
        check_outcomes(exchange.report(log, fresh, book, k), row)
        assert control_receipts(log, fresh, book, pair_lab, k) == row["receipts"]


def test_half_count_replay_rejects_other_changes():
    archived = np.zeros((2, 2, 15), dtype=int)
    fresh = archived.copy()
    fresh[:, 0, 14] = phase.COPIES
    compare_lab(fresh, archived, np.array([0.5]))
    with pytest.raises(AssertionError):
        compare_lab(fresh, archived, np.array([0.49]))
    fresh[1, 0, 14] = 0
    with pytest.raises(AssertionError):
        compare_lab(fresh, archived, np.array([0.5]))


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
