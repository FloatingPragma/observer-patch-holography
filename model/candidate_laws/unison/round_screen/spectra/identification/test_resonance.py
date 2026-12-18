"""Audit the force comparison without using the chart to choose a frequency or a weight."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import t

from model.candidate_laws.unison.round_screen import geometry, law, receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, resonance, standards,
)


def test_control_ratios_and_interval_enclosure():
    # Cross-check the sine coefficients and the worst-case variance multipliers.
    rng = np.random.default_rng(1284)
    T = 73
    g = np.array([0, 1, 0, 2, 1, 1])
    y = rng.normal(size=(T-1, len(g)))
    u = np.arange(1, T)
    sine = np.sqrt(2/T)*np.sin(np.pi/T*np.outer(u, u))
    obs = resonance.bands(y, g)
    direct = sine @ y @ np.eye(3)[g]
    np.testing.assert_allclose(obs, direct, atol=1e-13)
    diff = np.diff(np.eye(T), axis=0)
    var = np.diag(sine @ diff @ diff.T @ sine.T)
    k = 6
    factor = np.maximum(1., var[k]/var)
    for extra in (0., .04, 100):
        assert np.all((var[k]+extra)/(var+extra) <= factor+1e-12)

    x = rng.normal(size=obs.shape)
    x[k] *= 10000
    y = obs+.03*x
    v = np.ones(3)
    err = np.full(3, .01)
    risk = .01
    fit = resonance.interval(y, x, v, err, k+1, risk)
    lo, hi = fit["bounds"]
    assert lo < .03 < hi
    # Substitute candidate gains in the original inequality across the weight box.
    for delta in rng.uniform(-1, 1, (20, 3)):
        for b in (lo-1e-7, hi+1e-7, -3., 12.):
            r = (y-b*x) @ (v+delta*err)
            scale = np.sqrt((np.sum(factor*r*r)-r[k]**2)/(T-2))
            assert abs(r[k]) > t.isf(risk/2, T-2)*scale
    assert resonance.interval(y, 0*x, v, err, k+1, risk)["bounds"] is None


def test_free_gain_changed_launch_and_unresolved_clock():
    # A recorded impulse well after launch belongs on the left of the rate equation.
    T = 300
    measurements = np.zeros((T, 2, 4))
    measurements[59, 0, 3] = 4.e4
    x = np.sin(np.arange(1, T)*np.pi*3/T)[:, None]*[1., 2.]
    measurements[:-1, :, 2] = measurements[1:, :, 0] = x
    weights = (np.array([0, 1]), np.ones(2), np.zeros(2))
    for gain in (0., .03, .17):
        measurements[1:, :, 1] = np.cumsum(measurements[1:, :, 3]-gain*x, axis=0)
        result = resonance.estimate(measurements, weights, .03, .001)
        assert result["estimate"] == pytest.approx(gain, abs=1e-12)
        assert result["bounds"][1]-result["bounds"][0] < 1e-10
    assert resonance.estimate(measurements[:2], weights, .03, .001)["bounds"] is None


def test_stations_against_chart_only_after_freeze(monkeypatch):
    book, launch, _ = receive.load(1804)
    _, observed, _ = receive.load(2804)
    _, test, _ = receive.load(3804)
    faces = book["faces"]
    with monkeypatch.context() as m:
        m.setattr(geometry, "chart", lambda _: pytest.fail("read supplied chart"))
        m.setattr(impulse, "paired", lambda *_: pytest.fail("matched difference"))
        fit = standards.calibrate(faces, launch["rate"][:, :, 1], observed)
        weights = resonance.weights(faces, fit)
        result = resonance.estimate(test["rate"], weights, fit.pin, resonance.RISK)
    group, centre, radius = weights
    chart = geometry.chart(faces)
    true = np.sqrt(chart.area)
    # A single common scaling must work for every address.
    assert np.max((centre-radius)[group]/true) <= np.min((centre+radius)[group]/true)+1e-14
    b = law.H*np.sqrt(1.5)/(2*chart.radius)
    assert result["bounds"] is None and result["margin"] < 0
    assert 0 < result["all_bands"][0] < b < result["all_bands"][1]
    record = json.loads(Path(resonance.__file__).with_suffix(".json").read_bytes())
    saved = record["levels"][3]["readings"][0]["pulse"]
    assert result["all_bands"] == pytest.approx(saved["all_bands"], abs=1e-10)


def test_response_budget_and_exclusions():
    # The maximum of a(b-a) can be in the interior, even with endpoint minima.
    case = dict(bounds=[.5, 3.], all_bands=[1., 2.])
    result = resonance.extra([.1, 1.1], [case])
    assert result == dict(kick=[1., 2.], extra=[0., 1.])
    assert resonance.extra([.1, 1.1], [dict(bounds=None)]) is None
    assert resonance.extra([3., 4.], [case])["extra"] == []
    assert resonance.extra([.1, 1.1], [case, dict(bounds=[3., 4.])])["kick"] == []

    data = json.loads(Path(resonance.__file__).with_suffix(".json").read_bytes())
    original = json.loads(Path(standards.__file__).with_suffix(".json").read_bytes())
    assert len(data["levels"]) == 5
    assert 5*data["calibration_risk"]+40*data["risk"] <= .05
    for row, previous in zip(data["levels"], original["levels"], strict=True):
        assert row["calibration"] == previous["calibration"]
        assert row["projections"] == previous["projections"]
        drift = row["drift"]
        assert drift[0] < previous["pin"] < drift[1]
        for pair, quiet in zip(row["readings"], previous["inputs"], strict=True):
            assert pair["quiet"]["source"] == quiet["source"]
            assert pair["pulse"]["source"]["run"] == quiet["source"]["run"]
            assert pair["pulse"]["source"]["active"] != quiet["source"]["active"]
            for result in pair.values():
                for key in ("bounds", "all_bands"):
                    if result.get(key):
                        lo, hi = result[key]
                        assert lo <= drift[1] and hi >= drift[0]
        if row["level"] >= 2:
            lo, hi = row["driven"]["kick"]
            assert 0 < lo < hi < 2*drift[0]
            assert row["driven"]["extra"][0] == 0.
