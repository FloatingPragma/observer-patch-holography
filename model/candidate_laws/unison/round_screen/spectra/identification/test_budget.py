"""Cross-check support, recorded dates, finite budgets and clock error guarantees."""

from itertools import product
import json
from math import exp, expm1, pi
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import geometry, law, radar, receive, series
from model.candidate_laws.unison.round_screen.spectra.identification import (
    budget, messages, restoring, single,
)


def test_two_deliveries_and_independent_support():
    got = budget.measure()
    saved = json.loads(Path(budget.__file__).with_suffix(".json").read_bytes())
    for key in ("receivers", "timing", "calibration", "series", "law"):
        assert got[key] == saved[key]
    archive = json.loads(Path(single.__file__).with_suffix(".json").read_bytes())
    assert got["calibration"] == archive["results"][0]["calibration"]["active"]
    timing = got["timing"]
    assert timing["triggers"] == [176, 180, 184, 188, 192]
    assert timing["returns"] == [83, 87, 91, 95, 99]
    assert got["paths"]["any_round"] == 3
    assert got["paths"]["signed_round"] == 5
    assert got["paths"]["hops"] == [[3, 3, 2], [2, 2, 1], [2, 2, 1]]
    # Law-side control. For disjoint supports at distance two, the first
    # nonzero coefficient is a product of two side terms. The pin drops out.
    faces = json.loads((series.DIRECTORY/"home.json").read_bytes())["faces"]
    sides = restoring.matrix(geometry.chart(faces))
    op = -(law.H**2)*(sides.T @ sides)
    a, d = faces[0][1:]
    b, c = faces[radar.B][:2]
    two = op @ op
    assert op[b, a] == op[c, d] == op[b, d] == op[c, a] == 0.
    gain = two[b, a]-two[c, a]-two[b, d]+two[c, d]
    for path in got["paths"]["paths"]:
        src, dst = path["corners"]
        assert path["direct"][1] == pytest.approx(op[dst, src], rel=.01)
        assert path["signed"] == pytest.approx([0., 0., gain], rel=.01)
    assert got["private"]["gaps"] == saved["private"]["gaps"]
    assert got["private"]["signs"] == saved["private"]["signs"]
    assert got["constant_per_interval"] == pytest.approx(saved["constant_per_interval"])
    assert np.array(got["private"]["gaps"])[np.array(got["private"]["signs"]) < 0].tolist() == [
        5, 17, 25, 4]
    for key, counts in (("first", (25, 10, 1)), ("gap", (132, 12, 8))):
        trials = got[key]["trials"]
        assert got[key] == saved[key]
        assert (sum(trials), max(trials), sum(got[key]["minus"])) == counts
    for key, expected in (("fixed", .41569), ("variable", .86649)):
        assert got[key]["matched_sum"] == pytest.approx(expected, abs=.00001)
        assert got[key] == pytest.approx(saved[key])
        assert got[key]["conversion_limit"] < budget.MATCH


def test_suppressed_fifth_reply_cannot_qualify():
    ref, book, _ = receive.both(1804)
    faces = ref["faces"]
    matrix, _ = single.fit(faces, book["rate"])
    taps = single.filter_coefficients(single.spectrum(matrix)[0][-1])
    record = messages.deposit(series, messages.SERIES)["muted"]
    inputs = messages.delivered(*series.muted_record(), record["receipts"])
    with pytest.raises(ValueError, match="unmatched"):
        budget.dates(messages.templates(matrix, faces), messages.extract(faces, *inputs), taps)


def test_lower_angles_on_sparse_and_correlated_hands():
    gaps = np.array([3, 1, 7, 4, 2])
    angles = np.linspace(0, 3*pi, 301)
    rejected = np.zeros_like(angles)
    for signs in product([-1, 1], repeat=len(gaps)):
        tape = np.zeros(sum(gaps), int)
        tape[gaps.cumsum()-1] = signs
        lower = budget.home_bound(tape, .01)["lower"]
        probability = np.prod((1+signs*np.cos(np.outer(angles, gaps)))/2, axis=1)
        rejected += probability*(angles < lower)
    assert max(rejected) <= .01
    # Eight perfectly correlated cosine signs count as one exposure.
    tape = np.ones((2, 16), int)
    tape[1, ::2] = -1
    lower = budget.shared_bound(tape, 1, 2, .02)["lower"]
    assert lower == pytest.approx(2*np.sqrt(.02))
    assert np.sin(lower/2)**2 < .02
    tape[0] = 0
    assert budget.shared_bound(tape, 1, 2, .02)["lower"] == 0.
    assert budget.limit(0., .1) is None


def test_finite_arrival_and_unresolved_wait():
    limits = budget.constant(3, 16, 6)
    gamma = limits["finite_return"]
    assert gamma == pytest.approx(.03970972)
    assert exp(-16*gamma)*(1+exp(-3*gamma)) == pytest.approx(1.)
    assert limits["horizon"] > gamma
    offsets, spans = [0, 4, 8, 12, 16], [6]*5
    for slope in (gamma, budget.MATCH*pi/6):
        result = budget.waiting(slope, offsets, spans)
        assert result["distance"] > 0
        # A fixed proper turnaround at that distance cannot give equal spans.
        d = result["distance"]
        factors = [(exp(-slope*(t+6))+d)/(exp(-slope*t)-d) for t in offsets]
        assert 0 < factors[0] < factors[-1] < 1
        for t, delay in zip(offsets, result["waits"], strict=True):
            assert delay > 0
            assert (2*result["distance"]+delay)*exp(slope*t) == pytest.approx(-expm1(-6*slope))
