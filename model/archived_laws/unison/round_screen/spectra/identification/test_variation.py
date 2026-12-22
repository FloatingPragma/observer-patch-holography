"""Exercise the necessary condition without assuming equally spaced reports."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen.spectra.identification import variation


def test_variable_step_control_and_absent_response():
    rng = np.random.default_rng(132)
    columns = rng.normal(size=(161, 17, 4))
    gain = np.linspace(.015, .020, 161)
    columns[:, :, 2] = columns[:, :, 0] + gain[:, None]*columns[:, :, 1]
    result = variation.drift(columns)
    assert result["amax"]/result["amin"] == pytest.approx(4/3)
    assert result["error"] < 1e-14
    columns[8, :, 1] = 0.
    with pytest.raises(ValueError, match="unexcited"):
        variation.drift(columns)


def test_integrate_unequal_gaps_at_both_placements():
    n, last = 16, 103
    # The first last steps cover a half turn. Use the subsequent 160
    # increments in the three bins just as in the actual hand comparison.
    rng = np.random.default_rng(948)
    for shift in (-.17, .14):
        for spread in (.01, .1, .3, .7):
            step = 1+spread*rng.random(10*n+1)
            step *= np.pi/step[:last].sum()
            optical = np.cumsum(step)
            u = optical-optical[5*n]-shift
            d = 2.96
            assert np.max(abs(u)) < d
            phase = np.diff(np.log(np.sin((d+u)/2)/np.sin((d-u)/2)))
            panel = dict(left=dict(upper=min(phase[:n//2])),
                         right=dict(upper=min(phase[-n//2:])),
                         middle=dict(lower=max(phase[5*n-n//2:5*n+n//2])))
            bound = variation.minimum_ratio(n, last, panel)
            assert bound <= step.max()/step.min()+1e-12


def test_necessary_variation_from_both_sign_bins():
    folder = Path(__file__).parent
    records = json.loads((folder/"variation.json").read_bytes())
    flight = json.loads((folder/"flight.json").read_bytes())["runs"]
    quiet = json.loads((folder/"width.json").read_bytes())["runs"]
    assert {r["run"] for r in records} == {x["run"] for x in flight if x["run"][1] in "34"}
    for record in records:
        source = next(x for x in flight if x["run"] == record["run"])
        assert record["active"] == source["active"]
        assert record["quiet"]["active"] == next(
            x["active"] for x in quiet if x["run"] == record["run"])
        n = 2**int(record["run"][1])
        assert record["amax"]/record["amin"] < 1+1e-12
        assert record["error"] < 1e-14
        assert record["weak"] > 1e5
        for key, ratios in variation.required(n, source).items():
            np.testing.assert_allclose(ratios, record["require"][key])
            if n != 16:
                continue
            J = source["markers"][key]["last"]
            for axis, r in zip(("even", "odd"), ratios, strict=True):
                panel = source[axis]
                peak = panel["middle"]["lower"]
                wing = max(panel[part]["upper"] for part in ("left", "right"))
                # Equivalent relation using squared half-angle cosines.
                assert r > (1.152 if key == "pin" else 1.184)
                assert r*wing*np.cos(36*np.pi/(J*r))**2 == pytest.approx(peak*np.cos(4*np.pi/J)**2)
