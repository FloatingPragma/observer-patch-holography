import json
from math import asinh, exp, log, hypot, sqrt
import numpy as np
import pytest

from . import blind, bound, lifts, pack, read, transfer


def saved(name):
    return json.loads((pack.HERE / (name + ".json")).read_text())


def test_actual_arms():
    x = read.report()
    assert set(pack.load()) == {
        "original",
        "meter",
        "short",
        "shortfar",
        "launch",
        "far",
        "stay",
        "one",
        "wait",
        "near",
        "prior",
    }
    for k, v in x.items():
        r, m = v["ring"], v["measurement"]
        assert sorted(r["calibration"].values()) == [-1, 0, 1]
        assert r["determinant_error"] < 1e-10 and r["discrepancy"] < 1e-10
        assert r["reserved"]["original"]["winding"] == {"54": 2, "55": 5}[k]
        for name, h in r["reserved"].items():
            assert h["max_error"] < 1e-10
            np.testing.assert_allclose(
                h["observed"],
                saved("reading")[k]["ring"]["reserved"][name]["observed"],
                atol=1e-12,
            )
        np.testing.assert_allclose(m["bd"], [1 / 9] * 2, atol=1e-12)
        assert m["residual_other"] < 1e-12 and m["omitted_local"] > 0.1
        assert m["delayed_design"] == 0 and m["opening_error"] < 1e-12


def test_missing_or_swapped_winding():
    with pytest.raises(ValueError):
        read.response({-1: 0.0, 0: 1.0, 2: 2.0}, 54)
    data = pack.load()
    mesh = pack.layout()
    c, op = read.operator(mesh)
    data["original"]["rate"][4, 335, 1] += 0.05
    with pytest.raises(ValueError, match="holdout"):
        read.estimate(55, data, mesh, c, op)


def test_lift_scores():
    q = saved("lifts")
    assert len(q["keys"]) == lifts.COUNT**2
    # Recompute all threshold sets from the four separate likelihood contributions.
    for where in ("local", "other"):
        scope = q[where]
        for k, group in enumerate(("first_three", "all_four"), 3):
            x = np.sum(np.array(scope["chi2_by_column"])[:, :k], axis=1)
            a = (x - x[0]) / 2
            r = scope[group]
            assert [p for p, y in zip(q["keys"], a, strict=True) if y <= log(100)] == r[
                "survivors"
            ]
            assert min(a[1:]) == pytest.approx(r["second_advantage"], abs=1e-3)
            assert (len(r["survivors"]) == 1) == (where == "other")
        assert scope["maximum_change_log_ratio"] < 0.001
    with np.load(pack.HERE / "prior.npz") as z:
        info, _ = blind.preparation()
        key, ordinary = next(lifts.forecasts(dict(z), info))
    assert key == (0, 0)
    y = lifts.outcomes(pack.load()["original"])
    residual = sum(np.sum((v - w) ** 2) / 3 for v, w in zip(ordinary, y, strict=True))
    assert 9000 < residual < 9360


def test_masked_predictions():
    x = blind.report()
    assert x["cut_error"] < 1e-10 and x["other_cut_error"] < 1e-10
    assert x["max_prediction_gap"]["loop"] < 1e-4
    for name in blind.ARMS:
        for where, r in x[name].items():
            for kind, v in r.items():
                assert v["agree"]
                assert v["log_ratio"] == pytest.approx(
                    saved("blind")[name][where][kind]["log_ratio"], abs=0.01
                )
                assert v["verdict"] == (
                    "unresolved" if where == "local" and kind == "opening" else name
                )
                assert v["log_ratio"] == pytest.approx(
                    (v["residuals"][1] - v["residuals"][0]) / 2, abs=1e-7
                )
    # Common noise remains visible. The two scores are dependent.
    for where, v in x["meter"].items():
        a, b = v["joint"], x["short"][where]["joint"]
        assert a["log_ratio"] - b["log_ratio"] == pytest.approx(
            a["separation"] ** 2, abs=0.002
        )


def test_out_of_sample():
    q = transfer.report()
    for k, v in q.items():
        for name in transfer.TAG:
            assert v[name]["local"]["joint"]["verdict"] == "unresolved"
            for where in ("local", "whole", "outside"):
                r = v[name][where]["joint"]
                assert r["log_ratio"] == pytest.approx(
                    saved("transfer")[k][name][where]["joint"]["log_ratio"], abs=0.001
                )
                assert abs(r["other_log_ratio"] - r["log_ratio"]) < 0.1
        assert v["ordinary"]["whole"]["joint"]["verdict"] == "unresolved"
        assert v["changed"]["whole"]["joint"]["verdict"] == "changed"
    assert q["next"]["ordinary"]["local"]["joint"]["width"] == 45


def test_interval_and_mode():
    x = bound.report()
    assert x["mode"]["trace"] < -2
    assert x["mode"]["peak"] / 9 < 4
    r = x["rounded"]
    assert (
        r["total"] < 0.122944
        and r["flat_factor"] > 2.22
        and r["arbitrary_squared"] < 0.217
    )
    assert x["paired_charts"]["mean_factor"] > 2.149
    assert max(x["example"]["period_caps"]) < 1
    # No timing rejection when the assumed length scale is small.
    assert bound.budget(1280, 0.05, [1 / 9] * 2)["flat_factor"] < 1


def test_two_different_geometries():
    c = 0.1365708
    charts = bound.degeneracy(c, 0.122944, 2082.0)
    u = charts["angular_limit"]
    # Independently solve Minkowski null condition between two moving
    # endpoints. Static delay follows from the hyperbolic cosine law.
    ratio = charts["single_leg_proper_ratio"]
    v = charts["flat_speed"]
    assert (ratio - 1) ** 2 == pytest.approx(
        v * v * ((ratio - 1) ** 2 + ratio * c * c), rel=1e-13
    )
    assert log(ratio) / u == pytest.approx(0.122944 / 2)
    assert np.arccosh(1 + (u * c) ** 2 / 2) / u == pytest.approx(0.122944 / 2)
    assert exp(2 * asinh(c * u / 2)) == pytest.approx(ratio)
    assert sqrt(charts["static_F"]) * hypot(1, u) == pytest.approx(1)
    assert 111 < ratio < 112
