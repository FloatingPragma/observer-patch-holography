"""Audit the two step measurements on records withheld from the response fit."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

from model.candidate_laws.unison.round_screen import geometry, law, receive, series
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, restoring, units,
)


def test_factor_and_nonoverlapping_detectors(monkeypatch):
    log, _, _ = receive.load(1804)
    faces = np.array(log["faces"])
    edges = units.sides(faces)
    chart = geometry.chart(faces)
    monkeypatch.setattr(geometry, "chart", lambda _: pytest.fail("metric read by calibration"))
    with np.load(Path(__file__).with_name("launch.npz"), allow_pickle=False) as data:
        learned, _ = impulse.identify(faces, data["response"])
    C, a = units.factor(learned, edges)
    assert abs(C-law.H*restoring.matrix(chart)).max() < 1e-11
    assert a == pytest.approx(law.H*np.sqrt(1.5)/(2*chart.radius), abs=1e-12)
    stars, pairs = units.select(edges)
    assert not np.any(np.isin(edges, stars).all(axis=1))
    assert np.unique(edges[pairs]).size == 2*len(pairs)
    with pytest.raises(ValueError, match="support"):
        units.factor(learned, edges[1:])
    broken = learned.copy()
    broken[tuple(edges[0])] += .01
    with pytest.raises(ValueError, match="reciprocal"):
        units.factor(broken, edges)


def test_independent_quiet_prefix_and_reversed_transfer():
    log, tape, _ = receive.load(series.SEED, folder=series.DIRECTORY)
    flux = receive.loads(log, tape)
    quiet = {key: v[:96] for key, v in tape.items()}
    faces = np.array(log["faces"])
    with np.load(Path(__file__).with_name("launch.npz"), allow_pickle=False) as data:
        learned, _ = impulse.identify(faces, data["response"])
    edges = units.sides(faces)
    direct, reverse = [units.compare(learned, edges, [(quiet, sign*flux[:96], series.SEED)])
                       for sign in (1, -1)]
    for key, value in (("material", 3.), ("fluctuation", 3.), ("precision", 1/3)):
        lo, hi = direct[key]
        assert 0 < lo < value < hi
    np.testing.assert_allclose(reverse["material"], -np.array(direct["material"])[::-1])
    assert direct["fluctuation"] == reverse["fluctuation"]
    with pytest.raises(ValueError, match="unforced"):
        units.compare(learned, edges, [(tape, flux, series.SEED)])


def test_recoil_inversion_at_equal_gains_and_empty_set():
    power = np.array([4., 4.])
    energy = np.array([2300., 2500.])
    observed = units.recoil(power, energy, 120, [1., 1.])
    quantiles = chi2.ppf([1-units.RISK/2, units.RISK/2], 240)
    np.testing.assert_allclose(observed, np.sqrt((energy.sum()/quantiles-4)/2))
    assert units.recoil(power, 0*energy, 120, [1., 1.]) == []
    assert units.recoil(power, energy, 0, [1., 1.]) is None


def test_response_equivalent_step_changes():
    results = json.loads(Path(units.__file__).with_suffix(".json").read_bytes())
    original = json.loads(Path(impulse.__file__).with_suffix(".json").read_bytes())
    for row, launch in zip(results["levels"], original["levels"], strict=True):
        assert row["training"] == launch["training"]
        assert [x["source"] for x in row["inputs"]] == [x["quiet"] for x in launch["comparisons"]]
        assert row["precision"][0] < law.S < row["precision"][1]
        for label in ("material", "fluctuation"):
            lo, hi = row[label]
            assert lo < 1/law.H < hi
            if row["level"] >= 3:
                assert lo > 1/(2*law.H) and hi < 2/law.H
    # A null time span or a missing transfer cannot identify the step.
    assert units.transfer(np.ones(2), dict(transfers=5, ff=0)) is None
