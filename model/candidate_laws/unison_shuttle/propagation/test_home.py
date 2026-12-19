"""Check a single-origin forecast without opening any other observer's packet."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.stats import norm

from . import before, home

HERE = home.HERE


def test_inputs_stop_at_previous_close():
    rng = np.random.default_rng(59)
    close = rng.normal(size=(205, 3))
    f = rng.integers(-1, 2, size=close.shape)
    series = home.weights(close, f)
    for t in (65, 100, 204):
        end = t - 1
        c, moves = close.copy(), f.copy()
        c[end:] = 1000
        moves[end:] = -10
        for key, x in home.weights(c, moves).items():
            np.testing.assert_array_equal(x[: t - 64], series[key][: t - 64])
            assert not np.allclose(x[t - 64 :], series[key][t - 64 :])
        raw = -np.mean(
            [close[j] + f[j + 1 : end].sum(axis=0) for j in range(end - 4, end)],
            axis=0,
        )
        np.testing.assert_allclose(series["raw"][t - 65], raw, atol=1e-12)
    other = home.weights(close + np.arange(3), f)
    np.testing.assert_allclose(other["centred"], series["centred"], atol=1e-11)


def test_exact_local_balance_and_intervals():
    # Synthetic instrument controls. These values are never research evidence.
    rng = np.random.default_rng(60)
    n = 201
    kick = rng.normal(size=(3, 3))
    f = rng.integers(-1, 2, size=(n, 3))
    impulse = rng.normal(size=(n, 3)) @ kick.T
    opening = np.vstack((np.zeros(3), np.cumsum(f + impulse, axis=0)))[:n]
    for h in home.HORIZONS:
        w = rng.normal(size=(n - 64 - h, 3))
        valid = rng.integers(2, size=len(w)).astype(bool)
        r = home.panel(w, h, valid, opening, f, kick, impulse)
        ix = np.arange(64, n - h)[valid]
        expected = (impulse[ix[:, None] + np.arange(h)].sum(1) * w[valid]).sum()
        for k in ("magnetic", "electric"):
            assert r[k]["contrast"] == pytest.approx(expected, abs=1e-10)
        # Direct comparison against the full covariance in window coordinates.
        d = abs(ix[:, None] - ix[None, :])
        eta = w[valid] @ kick
        var = (39 / 25) * np.sum((eta @ eta.T) * np.maximum(0, h - d))
        assert r["magnetic"]["se"] ** 2 == pytest.approx(var)
        var = 3 * np.sum((w[valid] @ w[valid].T) * (2 * (d == 0) - (d == h)))
        assert r["electric"]["se"] ** 2 == pytest.approx(var)
        assert (
            home.limits(home.panel(w, h, valid & False, opening, f, kick, impulse)) == 0
        )


def test_three_surveys():
    data = json.loads((HERE / "home.json").read_bytes())
    assert data["plan"] == sha256((HERE / "HOME_PLAN.md").read_bytes()).hexdigest()
    assert data["cutoff"] == home.Z == norm.isf(0.01 / 192)
    focus = json.loads((HERE / "focus.json").read_bytes())
    for key, n in (("long", 4388), ("short", 514), ("held", 1717)):
        assert data[key + "_digest"] == focus[key + "_digest"]
        assert len(data[key]) == 16
        for row in data[key]:
            h = row["h"]
            if not row["quiet"]:
                assert row["count"] == n - h - 64
            success = home.limits(row) > home.GAIN
            assert success == (
                (key == "long" and h in (1, 4))
                or (
                    key == "held"
                    and (h == 4 or (h == 1 and row["weight"] == "raw" and row["quiet"]))
                )
            )
            assert not all(
                row[k]["contrast"] < -home.Z * row[k]["se"]
                for k in ("magnetic", "electric")
            )


def test_held_protocol():
    pin = HERE / "before_l3"
    manifest = (pin / "manifest.json").read_bytes()
    data = json.loads(manifest)
    assert data["frozen"] == before.pins()
    report = json.loads((HERE / "before.json").read_bytes())
    assert report["manifest"] == sha256(manifest).hexdigest()
    case = data["cases"][before.KEY]
    assert report["writes"] == case["writes"] and case["strict"] == 188
    assert report["cutoff"] == before.Z == norm.isf(0.01 / 8)
    assert report["gain"] == 1 / 64
    a, b = json.loads((pin / "receipts.json").read_bytes())[before.KEY]
    assert a["active_sha256"] == b["active_sha256"]
    assert (a["receiver"], b["receiver"]) == (0, 1279)
    for receipt in (a, b):
        assert receipt["last_repair"] == report["writes"]
        assert receipt["seal"] == receipt["last_receipt"] + 1
    assert report["writes"] == 4128
    assert [r["count"] for r in report["rows"]] == [4060, 3627]
    assert [r["quiet"] for r in report["rows"]] == [False, True]
    assert [a["seal"], b["seal"]] == [4176, 4172]
    for row in report["rows"]:
        assert row["h"] == 4 and row["weight"] == "raw"
        for k in ("electric", "magnetic"):
            meter = row[k]
            assert meter["gain"] > meter["width"] > 0
            assert meter["gain"] == pytest.approx(
                meter["contrast"] / 32 - row["norm"] / 4096
            )
            assert meter["width"] == pytest.approx(before.Z * meter["se"] / 32)
