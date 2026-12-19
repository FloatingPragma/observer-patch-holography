"""Meter independence, alternate pricing and timing witnesses."""

import json
import math

from flint import arb, ctx
import numpy as np
import pytest

from ..wall_clock import replication
from . import audit_work, drive, floor, history, loop, transit, validation, work
from .test_interior import inputs, saved


def test_radial_bounds():
    with ctx.workprec(160):
        # Positive numerator for j1 at the upper end. For smaller
        # arguments use the sign of the derivative x sin(x).
        x = arb(335) / 100
        assert x.sin() - x * x.cos() > 0
        for degree, lo, hi in [(1, 208, 209), (2, 334, 335)]:
            for q, sign in [(lo, 1), (hi, -1)]:
                x = arb(q) / 100
                j0 = x.sin() / x
                j1 = (j0 - x.cos()) / x
                j2 = 3 * j1 / x - j0
                d = (j0 - 2 * j1 / x) if degree == 1 else (j1 - 3 * j2 / x)
                assert d * sign > 0
    assert 3.34**2 - 2.09**2 > 6.78
    assert (3.35 / 2.08) ** 2 < 2.6
    _, _, info, _ = next(inputs())
    k = work.kg.instrument(info)["k"][:8]
    for n, bound, speed in [(0, 0.058, 0.093), (1, 1.609, 0.488), (2, 3.159, 0.683)]:
        phases = 2 * np.arcsin(k / 6) + 2 * math.pi * n
        ratio = (phases[3] / phases[0]) ** 2
        assert ratio > 2.6 if n == 0 else ratio < 1.04
        if n < 2:
            assert ((phases[3] + 2 * math.pi) / phases[0]) ** 2 > 2.6
        assert phases[3] ** 2 - phases[0] ** 2 < bound < 6.78 * speed**2


def test_other_end_and_detector_isolation():
    key, _, info, tape = next(r for r in inputs() if r[0] == "L2-761096")
    row = saved("work")["panels"]["new_any"][key]
    data = audit_work.channels(info, tape)
    assert audit_work.limits(data, row) < 1e-9
    actual = floor.evaluate(info, tape)
    assert audit_work.floor_check(info, data, actual) < 1e-9
    assert audit_work.floor_check(info, data, saved("floor")["cases"][key]) < 1e-9
    cut = actual["ball"]["label"]
    # A change in one real trace is a software control, never evidence.
    edited = dict(tape, rate=tape["rate"].copy())
    edited["rate"][0, :, 0] += 1.0
    other = floor.evaluate(info, edited)
    assert other["ball"]["label"] == cut
    assert other["ball"]["margin"] == pytest.approx(actual["ball"]["margin"])
    for method in ("paired", "combined"):
        delta = np.subtract(
            other["ball"][method]["value"], actual["ball"][method]["value"]
        )
        np.testing.assert_allclose(delta, 164.4 / 5)
    expected = history.read(info, tape)["ball"]
    repeated = history.read(info, edited)["ball"]
    np.testing.assert_allclose(expected["weights"], repeated["weights"])
    np.testing.assert_allclose(np.subtract(repeated["gap"], expected["gap"]), 164.4 / 5)
    stored = saved("history")["cases"][key]["ball"]
    np.testing.assert_allclose(expected["z"], stored["z"], atol=1e-7)


def test_two_forecasts_and_prices():
    key, _, info, tape = next(inputs())
    row = loop.compare(info, tape)
    assert row["difference"] < 1e-8
    assert row["n"] == 24 * info["passes"]
    assert row["impulse"]["n"] == 8 * (info["passes"] // 2)
    ref = saved("loop")["panels"]["new_any"][key]
    for name in ("loop", "accumulated"):
        for price in ("midpoint", "net", "raw"):
            assert row["study"][name][price]["ratio"] == pytest.approx(
                ref["study"][name][price]["ratio"], rel=1e-7
            )
    fake = dict(tape, lo=tape["lo"].copy(), hi=tape["hi"].copy())
    fake["lo"][0] += 100
    fake["hi"][0] += 100
    with pytest.raises(ValueError, match="blank"):
        work.read(info, fake)


def test_cycle_arithmetic():
    key, _, info, _ = next(inputs())
    report = saved("transit")
    assert len(report["cases"]) == 136
    row = transit.check(info, transit.geometry(info))
    for name in ("hand", "all"):
        assert row[name]["lower"] == pytest.approx(report["cases"][key][name]["lower"])
        for data in report["cases"].values():
            c = data[name]["cycle"]
            assert all(x["start"] == c[i - 1]["end"] for i, x in enumerate(c))
            speed = sum(x["length"] for x in c) / (len(c) * report["scale"])
            assert speed == data[name]["lower"]
            assert 0 < data[name]["limit"] - speed < 2e-6
    assert sum(r["hand"]["lower"] > 0.683 for r in report["cases"].values()) == 71
    assert all(r["all"]["lower"] > 0.889 for r in report["cases"].values())


def test_recompute_groups():
    check = saved("audit_work")
    local = saved("floor")
    remote = saved("validation")
    assert remote["pins"] == replication.PINS
    assert len(check) == 136 and max(max(x.values()) for x in check.values()) < 1e-7
    groups = [p["cases"] for p in remote["panels"].values()]
    combined = {**groups[0], **groups[1]}
    assert len(set(local["cases"]) | set(combined)) == 136
    for cases, record, limit in [
        (local["cases"], local["groups"]["all"], floor.LIMIT),
        (combined, remote["pool"], validation.LIMIT),
    ]:
        table = floor.pool(list(cases.values()), limit)
        assert table["one_combined"] is None
        assert max(table["ball_paired"]["z"]) < limit
        assert min(table["ball_combined"]["z"]) > limit
        np.testing.assert_allclose(
            table["ball_combined"]["lower"], record["ball_combined"]["lower"]
        )
        assert all(max(c["ball"]["combined"]["z"]) < limit for c in cases.values())
    for p in remote["panels"].values():
        result = validation.summary(p["cases"])
        for name in ["paired", "combined"]:
            np.testing.assert_allclose(result["all_" + name], p["pool"]["all_" + name])
            key = "ball_" + name
            for field in ("z", "lower"):
                np.testing.assert_allclose(result[key][field], p["pool"][key][field])
    h = json.loads((drive.HERE / "history.json").read_text())
    assert h["cases"].keys() == check.keys()
    for row in h["cases"].values():
        for name in ("ball", "slow"):
            if row[name] is None:
                continue
            r = row[name]
            assert min(r["weights"]) >= 0 and sum(r["weights"]) == pytest.approx(1)
            assert r["control"] < 1e-7
            np.testing.assert_allclose(r["gap"] / np.sqrt(r["variance"]), r["z"])
