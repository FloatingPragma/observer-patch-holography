"""Audit uncertainty propagation without making a matched-noise comparison."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import beta

from model.candidate_laws.unison.round_screen import geometry, law, receive, series
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, restoring, standards, units,
)


def test_projection_endpoints_and_pilot_independence():
    rng = np.random.default_rng(832)
    pilot = rng.normal(size=(500, 2))
    design = 2*pilot+rng.normal(size=pilot.shape)
    truth = np.array([3., 2.])
    response = design @ truth+rng.normal(size=500)
    centre, width = standards.project(pilot, design, response, .01)
    assert np.all(abs(centre-truth) < width)
    # Replacing the pilot basis by another basis of its span preserves the bounds.
    alternative = standards.project(pilot @ np.array([[1., 3.], [2., 4.]]), design, response, .01)
    np.testing.assert_allclose(alternative, (centre, width))
    # In one dimension directly substitute both roots in the pivot.
    centre, width = standards.project(pilot[:, :1], design[:, :1], response, .01)
    u = pilot[:, 0]/np.linalg.norm(pilot[:, 0])
    for coefficient in (centre-width, centre+width):
        residual = response-design[:, :1] @ coefficient
        assert (u @ residual)**2/(residual @ residual) == pytest.approx(beta.isf(.01, .5, 249.5))
    with pytest.raises(ValueError, match="unresolved"):
        standards.project(0*pilot, design, response, .01)
    with pytest.raises(ValueError, match="unbounded"):
        standards.project(pilot, 0*design, response, .01)


def test_blind_calibration_against_independent_operator(monkeypatch):
    log, launch, _ = receive.load(1804)
    other, observed, _ = receive.load(2804)
    assert log["faces"] == other["faces"]
    with monkeypatch.context() as m:
        m.setattr(geometry, "chart", lambda _: pytest.fail("metric read by calibration"))
        m.setattr(impulse, "paired", lambda *_: pytest.fail("matched difference"))
        result = standards.calibrate(log["faces"], launch["rate"][:, :, 1], observed)
    chart = geometry.chart(log["faces"])
    actual = law.H*restoring.matrix(chart)
    np.testing.assert_array_equal(actual.indices, result.sides.indices)
    assert np.all(abs(result.sides.data-actual.data) < result.error.data)
    assert abs(result.pin-law.H*np.sqrt(1.5)/(2*chart.radius)) < result.radius

    extra, tape, _ = receive.load(series.SEED, folder=series.DIRECTORY)
    flux = receive.loads(extra, tape)
    quiet = {key: v[:96] for key, v in tape.items()}
    packet = [(quiet, flux[:96], series.SEED)]
    edges = units.sides(log["faces"])
    reference = standards.compare(result, edges, packet)
    # Enclose joint changes to every side and the pin, including the corners
    # of the box and several interior perturbations.
    rng = np.random.default_rng(883)
    for k in range(10):
        C = result.sides.copy()
        changes = (-1., 1.)[k] if k < 2 else rng.uniform(-1., 1., size=C.nnz)
        C.data += changes*np.sign(C.data)*result.error.data
        pin = result.pin + (-1)**k*result.radius
        exact = standards.Calibration(C, 0*result.error, pin, 0.)
        new = standards.compare(exact, edges, packet)
        for larger, smaller in ((reference["material"]["bounds"], new["material"]["bounds"]),
                                (reference["fluctuation"], new["fluctuation"])):
            assert larger[0] <= smaller[0] <= smaller[1] <= larger[1]


def test_distinct_origins_and_small_sphere_failures():
    results = json.loads(Path(standards.__file__).with_suffix(".json").read_bytes())
    original = json.loads(Path(impulse.__file__).with_suffix(".json").read_bytes())
    assert len(results["levels"]) == 5
    assert 20*results["risk"] <= .05
    for row, launch in zip(results["levels"], original["levels"], strict=True):
        assert row["projections"] == launch["training"]["pulse"]
        assert row["calibration"] == launch["comparisons"][0]["pulse"]
        assert [x["source"] for x in row["inputs"]] == [x["quiet"] for x in launch["comparisons"][1:]]
        assert row["precision"][0] < law.S < row["precision"][1]
        for bounds in (row["material"]["bounds"], row["fluctuation"]):
            assert bounds[0] < 1/law.H < bounds[1]
            if row["level"] >= 3:
                assert bounds[0] > 1/(2*law.H) and bounds[1] < 2/law.H
        if row["level"] < 3:
            assert row["fluctuation"][0] == 0.
    assert standards.material(dict(transfers=5, ff=4., d2=.5, f2=4.), 2.) is None
