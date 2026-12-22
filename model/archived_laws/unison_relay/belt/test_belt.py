"""Check every stored score, independently reconstruct impulse, test countermodels."""

import json
from math import log, sin, sqrt
import numpy as np
import pytest
from scipy.integrate import quad
from ..echo.test_echo import compare
from . import delay, read, release, runs, wait, two_way, two_way_runs


def exact(name, module):
    x = module.report()
    compare(x, json.loads((runs.HERE / f"{name}.json").read_bytes()))
    return x


def test_source_and_sender():
    r = exact("read", read)
    assert (r["arms"], r["writes"], r["distinct"], r["seals"]) == (
        366,
        15298,
        266,
        7320,
    )
    for b in r["by_q"]:
        assert b["correct"] == 64 and b["covered"] == 62
        assert abs(b["kinetic"] - b["q"] ** 2 / 2) < 0.01
    assert len(r["rows"]) == 64 and len(r["returned"]) == 18
    assert min(r["log_gain"]) > log(100)
    assert min(r["support"]["return_peak"]) > 0.15
    assert r["support"]["outbound_peak"][-1] < 1e-10
    assert r["support"]["prior_peak"] == 0
    assert sum(sum(k["first_changed"]) for k in r["release"]) == 7
    assert sum(bool(x) for k in r["release"] for x in k["changed_duration"]) == 47
    # Every scored source is a one-history statistic. Remove all other keys.
    key, (i, t, h) = next(runs.load())
    assert read.scale({"close": t["close"][:36]}) == read.scale(t)
    np.testing.assert_array_equal(
        read.sender(t), read.sender({k: t[k] for k in ("lo", "hi", "rate", "close")})
    )


def test_release():
    r = exact("release", release)
    assert (r["runs"], r["distinct"], r["writes"], r["seals"]) == (192, 192, 8283, 3840)
    assert r["earliest"] == 38 and r["breaks"] == 34
    assert sum(row["unequal_duration"] for row in r["by_q"]) == 24
    assert [row["first"] for row in r["by_q"]] == [-28, -30, -31]
    assert [row["opposite"] for row in r["by_q"]] == [31, 30, 28]
    for row in r["by_q"]:
        assert row["predicted"] - row["initial"] == pytest.approx(1 / 72 - row["q"] / 6)
    with pytest.raises(ValueError, match="active"):
        release.forecast(None, None, np.ones(20), None)


def test_lag_models():
    early = exact("delay", delay)
    late = exact("wait", wait)
    assert (late["arms"], late["seals"], late["writes"]) == (18, 360, 4823)
    for x in early["traces"]:
        assert x["withheld_error"] < 1e-10
        assert x["speed"] == pytest.approx(0.3462092141281356)
    for x in late["traces"]:
        assert x["exit"] == (9 if x["s"] == -1 else 10)
        assert x["prior"] < 1e-10
    for g, results in ((33, early), (257, late)):
        for row in results["ratios"]:
            for k in ("ordered", "fluid", "shell"):
                C = row[k]
                assert 0 < C < 0.5
                z, j = delay.model(C, k)
                assert 2 * j / row["speed"] + (
                    g - 4 - row["early_exit"]
                ) * z == pytest.approx(g + 2 + row["head_start"], abs=1e-8)
                if k == "shell":
                    exterior = quad(lambda x: sqrt(1 - C) / (1 - C / x), 0.5, 1)[0]
                    assert j == pytest.approx(z / 2 + exterior, abs=1e-10)
    for model in early["examples"]:
        # Check the proposed common offset directly against each recorded bin.
        z, d = model["z"], model["d"]
        for idx, g in enumerate((5, 6, 33, 257)):
            if g == 257 and model["C"] == 0.01:
                assert model["windows"][idx][0] > model["windows"][idx][1]
                continue
            assert model["windows"][idx][0] < -0.09 < model["windows"][idx][1]
            assert -0.09 + 3 * z < 1 + d < -0.09 + 4 * z
            assert g + 2 < -0.09 + g * z + d < g + 3


def test_reciprocal():
    r = exact("two_way", two_way)
    assert (r["arms"], r["writes"], r["seals"]) == (24, 3440, 480)
    assert max(r["gradient"].values()) < 1e-10
    assert r["ratios"][1]["lower"] == 31 / 32
    assert r["ratios"][1]["upper"] == 32 / 31

    def kick(x):
        return 12 * (sin(x / 3) + sin(x / 2)) / 25

    h = kick(kick(1 / 3) / 3)
    for row in r["traces"]:
        assert row["first"] == row["g"] + 3
        assert row["SH"] == pytest.approx(3 * kick(2 * h / 3), abs=1e-12)
        assert abs(row["AB"] + row["SH"]) < 1e-12
    _, c = read.radar.calibration()
    L = c.T @ c
    for i, js in [(0, [9, 10]), (9, [0]), (10, [0])]:
        ids = np.flatnonzero(abs(c[js]).sum(0))
        assert not c[i, ids].any() and not (L @ c[i])[ids].any()
    x = c[0]
    span = np.stack((x, L @ x - 6 * x, c[9]), axis=1)
    assert np.max(np.sum(abs(span), axis=1)) == 1
    np.testing.assert_array_equal(
        L @ span, span @ np.array([[6, 2, 0], [1, 4, -1], [0, -2, 6]])
    )
    # A changed final receiver value must be rejected by the onset test.
    group = {
        m: arm
        for (_, q, g, m), (_, arm) in zip(
            two_way_runs.cases(), two_way_runs.load(), strict=True
        )
        if q == 0 and g == 5
    }
    group["A"][1]["close"][7, 0] += 0.01
    with pytest.raises(AssertionError):
        two_way.compare(group, 5)


def test_saved_local_predictions():
    from . import interval, mail

    for name, reader, total in (("mail", mail, 8350), ("interval", interval, 8204)):
        r = exact(name, reader)
        assert (r["arms"], r["seals"], r["writes"]) == (48, 960, total)
        assert all(row["tail"] < 0.005 for row in r["by_site"].values())
    assert all(x[site]["early"] == 0 for x in r["rows"] for site in ("1", "11"))
    assert all(x["correct"] == 43 for x in r["by_site"].values())
    assert r["both"] == 38
