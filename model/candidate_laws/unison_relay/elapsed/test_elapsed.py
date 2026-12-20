"""Compare independent detector traces, masked against all actual signs."""

import json
from math import sqrt
import numpy as np
import pytest
from flint import ctx
from . import (
    check,
    runs,
    ordinary,
    ordinary_runs,
    geometry,
    inverse as inv,
    transfer,
    alternatives as alt,
)
from .. import trace
from ..echo.test_echo import compare
from ...unison_reply import front


def saved(name):
    return json.loads((runs.HERE / (name + ".json")).read_bytes())


def test_coverage():
    result = inv.report()
    compare(result, saved("forecast"))
    assert len(result["rows"]) == 20
    compare(alt.forecast(), saved("extra_forecast"))
    checked = check.report()
    compare(checked, saved("check"))
    assert checked["counts"] == dict(
        legs_resolved=13, sum_resolved=15, loss_excluded=17
    )
    assert checked["shifted_excludes"] == 20 and checked["after"] == 18
    assert sum(z["histories"] for z in checked["scans"]) == 1566
    assert sum(z["writes"] for z in checked["scans"]) == 5496
    for key, row in checked["rows"].items():
        if "extra" in row:
            x = row["extra"]
            assert x["nominal"] and x["alternative"] == x["strip"]


def test_shifted_clock():
    r = transfer.report()
    compare(r, saved("transfer"))
    assert r["resolved"] == 5
    for case in r["rows"].values():
        assert case["phase_one"]["signs"] == [1, -1]
        assert case["strip"] != case["resolved"]
        assert case["phase_zero_only"]["left"] < case["phase_zero_only"]["right"]


def test_independent_original_detector_forecasts():
    saved_rows = alt.data()
    for seed, a, b, (i, t, h) in runs.panel():
        b1 = saved_rows[str(seed)]
        for j in range(4):
            p = trace.probabilities((i, t, np.zeros_like(h)), j, origin=a)[1, a]
            lo, hi = b1["thresholds"][j]
            assert lo - 1e-11 < p < hi + 1e-11
        # The reader itself rejects unused instrument channels.
        with pytest.raises(ValueError):
            inv.transport(i, t, a, b)
        with pytest.raises(ValueError):
            inv.transport(i, {k: t[k][:2] for k in ("lo", "hi", "lab")}, a, a)


def test_independent_returns_and_orientation():
    with ctx.workprec(144):
        for seed, a, b, (i, t, h) in runs.panel():
            r = alt.data()[str(seed)]
            m = front.field.layout(i)
            # Reverse the independent path walk starting at the detector.
            v = ordinary.predict(
                m, front._words(i)[:2], {n: t[n][:2] for n in ("lo", "hi", "lab")}
            )[a]
            assert v["positions"] == [a, b, a]
            assert v["p"]["nominal"] == pytest.approx(r["thresholds"][0][0], abs=1e-11)
            setup, path = inv.factors((i, t, h), a, b)
            assert [list(e) for e in path] == r["path"]
            assert any(
                abs(float(x)) > 1e-5
                for x in np.sin((t["lo"][0] - t["hi"][0]) / sqrt(12))
            )
            assert setup[1] > 0


def test_sequential_reports():
    r = ordinary.report()
    compare(r, saved("ordinary"))
    assert (r["panel"], r["stops"], r["first"], r["all"]["n"], r["returns"]["n"]) == (
        96,
        [6, 20],
        571,
        819,
        6,
    )
    assert {k for k, z in r["all"]["comparisons"].items() if not z["passes"]} == {
        "small",
        "slower",
    }
    assert not any(z["passes"] for z in r["returns"]["comparisons"].values())
    for key, (i, t, h) in ordinary_runs.load():
        readings = r["cases"][key]["readings"]
        predicted = trace.probabilities((i, t, np.zeros_like(h)))
        # Includes the next signs of any reset hands as a separate draw audit.
        rng = np.random.default_rng([int(key), 638])
        for k, z in enumerate(h[:2]):
            hits = np.flatnonzero(z)
            assert ((rng.random(len(hits)) < predicted[k, hits]) == (z[hits] > 0)).all()
        expected = sorted(
            [a, c] if b is None else [a, b, c] for a, b, c in runs.tags(i, t)
        )
        assert sorted(z["positions"] for z in readings) == expected
        for reading in readings:
            path = reading["positions"]
            prob = predicted[len(path) - 2, path[-1]]
            assert abs(reading["p"]["nominal"] - prob) < 1e-11


def test_optical_limits():
    r = geometry.report()
    compare(r, saved("geometry"))
    assert r["monotone"]["peak_lower"] > 1.01415
    assert r["distance_at_one"] < 0.037274
    assert r["regular_ball"]["radius_upper"][-1] < 0.020181
    assert r["minimum_margin"] > 1e-8
    for (a, b), edge in zip(
        zip(geometry.CHAIN, geometry.CHAIN[1:]), r["chain"], strict=True
    ):
        assert {a, b} == {edge["origin"], edge["mid"]}
        assert edge["upper_at_one"] >= sqrt(1 - (edge["lower"] / 2) ** 2) - 1e-12
    # A faster lapse can satisfy the path-length inequality. It still
    # needs an independent measurement and a common geometry.
    assert sum(sqrt(1 - (e["lower"] / 2.04) ** 2) for e in r["chain"]) > 1
