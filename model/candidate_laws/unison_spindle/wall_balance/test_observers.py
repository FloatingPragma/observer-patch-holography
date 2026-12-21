"""End-to-end checks on the named observers, interpolation and moving frames."""

import json

import numpy as np
import pytest
from scipy.stats import ncx2

from ...unison_loom import relativity as kg
from . import (
    acceleration,
    areas,
    arrivals,
    boosts,
    independent,
    power,
    smooth,
    stations,
)

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def stored(name):
    return json.loads((power.HERE / (name + ".json")).read_bytes())


def test_archived_seals_and_classifications():
    summaries = stored("areas")
    reports = stored("arrivals")["cases"]
    second = stored("independent")["cases"]
    assert len(second) == len(reports) == 20
    positive = complete = 0
    for panel in summaries["panels"].values():
        for key, row in panel["cases"].items():
            r = reports[key]
            assert len(r["seals"]) == 320 and min(r["seals"]) > r["stop"]
            n = np.sum(np.array(row["station_lower"]) > 0)
            assert n == row["positive"] == second[key]["count"]
            assert second[key]["error"] < 1e-8
            positive += n
            complete += int(n == 320)
    assert (positive, complete) == (3816, 3)
    base = power.HERE / "fresh" / "spindle"
    key = "L2-741140"
    row = power.manifest(base, power.FRESH)[key]
    assert arrivals.all_homes(base / "records" / key, row) == reports[key]


def test_real_projections_and_boost_bounds():
    cal = stored("power")["calibration"]
    saved = stored("areas")["panels"]["fresh"]["cases"]
    constrained = stored("boosts")["cases"]
    assert sum(r["positive"] for r in constrained.values()) == 794
    for key, row in stored("independent")["cases"].items():
        assert row["moving_count"] == constrained[key]["positive"]
        assert row["moving_error"] < 1e-7
    assert all(r["min_margin"] > 0 for r in constrained.values())
    for key, info, tape, *_ in power.receipts("fresh"):
        inst = kg.instrument(info)
        model = cal["model"]
        _, a, b, _ = power.projected(info, tape)
        data = (a + b) / 2
        lam, V = areas.components(areas.instruments(info, inst, model))
        limit, scores = areas.evaluate(lam, V, data)
        np.testing.assert_allclose(limit, saved[key]["station_lower"], atol=1e-8)
        coeff, again = independent.read(info, tape, cal)
        np.testing.assert_allclose(lam, coeff, atol=1e-11)
        np.testing.assert_allclose(scores, again, atol=1e-8, rtol=1e-8)
        R, lengths = boosts.probes(info, inst, model)
        lo, bounds = boosts.limits(data, R, lengths)
        np.testing.assert_allclose(lo, constrained[key]["lower"], atol=1e-8)
        # Direct tail checks at home 0, avoiding the quadratic reduction.
        v = data @ R[0].T
        for j, (start, end) in enumerate([(0, 1), (1, 3), (3, 5)]):
            df = len(data) * (end - start)
            score = np.sum(v[:, start:end] ** 2) / (1.5 * lengths[start])
            mu = bounds[0, j] * len(data) / (1.5 * lengths[start])
            if mu > 0:
                tail = (ncx2.sf if j == 1 else ncx2.cdf)(score, df, mu)
                assert tail == pytest.approx(boosts.TAIL, abs=1e-10)


def test_rest_acceleration_and_initial_control():
    r = stored("acceleration")
    v = stored("power")["calibration"]["model"]["speed"]
    rows = r["cases"]
    shift = acceleration.changes(v)
    over = np.stack([np.array(a["energy"]) / a["mean_square"] for a in rows.values()])
    assert (over > 0).all()
    assert [(over < s).sum() for s in shift] == [0, 0, 0, 0, 67, 807, 1972, 3465, 5129]
    assert np.max(over) < (2 * np.pi * 1024 / v) ** 2 / 60
    # Recreate one complete trajectory from delivered inputs.
    key, info, tape, *_ = next(power.receipts("fresh"))
    model = stored("power")["calibration"]["model"]
    result = acceleration.compare(info, tape, model)
    for tag in ("mean_square", "energy", "kinetic"):
        np.testing.assert_allclose(result[tag], rows[key][tag], atol=1e-7, rtol=1e-7)


def test_time_interpolation_and_volume():
    data = stored("power")
    model = data["calibration"]["model"]
    key, info, tape, *_ = next(power.receipts("fresh"))
    example = smooth.test_history(info, tape, model)
    assert example["loss"] == pytest.approx(
        stored("smooth")["panels"]["fresh"]["cases"][key]["loss"]
    )
    for name, group in data["panels"].items():
        report = stations.readings(group["pool"], model["beta"])
        actual = stored("stations")["panels"][name]["pool"]
        np.testing.assert_allclose(
            report["volume_coefficient"], actual["volume_coefficient"]
        )
        assert report["volume_coefficient"][0] > 0
    # The flat solution gives (1+z)^2. Integrating from the two
    # sides of the cut gives opposite signs at second order.
    d = 0.005
    for s in (-1, 1):
        assert s * ((1 + s * d) ** 3 - 1) / 3 == pytest.approx(d + s * d**2 + d**3 / 3)


def test_moving_ball_cancels_all_temporal_terms():
    for r in stored("examples")["cases"].values():
        G = np.array(r["observer_zero"]["ricci"])
        for offset in [-100.0, 0.0, 100.0]:
            F = G.copy()
            F[0, 0] += offset

            def one(angle):
                u = np.array([np.sqrt(2), np.cos(angle), np.sin(angle), 0])
                return u @ F @ u

            def pair(a):
                return (one(a) + one(a + np.pi)) / 2

            q = np.pi / 4
            np.testing.assert_allclose(
                [pair(0) - pair(2 * q), pair(q) - pair(3 * q)],
                r["observer_zero"]["directional"],
                atol=1e-12,
            )
