"""Independent phase, aperture and causal mark checks for the local record clocks."""

from fractions import Fraction
from math import cos, sin, sqrt

import numpy as np
import pytest

from model.executable_model.carrier import CELL_SEAMS
from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import timing


def test_independent_port_clock_spectra_and_count_bounds():
    for owner in (timing.SOURCE, timing.RECEIVER, timing.SECOND_RECEIVER):
        source = owner == timing.SOURCE
        ports = timing.chip(owner)[0]
        assert all((a, b) in CELL_SEAMS for i, a in enumerate(ports) for b in ports[i+1:])
        gap = 1.5 if source else 1.
        swing = sqrt(2)/3 if source else .5
        expected_rate = gap*timing.UNIT
        record = timing.calibration(owner)
        lo, hi = record["radians_per_pulse"]
        assert lo <= expected_rate <= hi
        for pulse, counts in enumerate(record["XY_counts"]):
            expected = [.5+swing*f(expected_rate*pulse) for f in (cos, sin)]
            err = np.abs(np.asarray(counts)/timing.SHOTS-expected)
            assert max(err) <= timing.PROB_ERROR
        duties = [1., .5, 0., 1.5, 2.] * 6
        measurement = timing.clock_panel(owner, 5, 26, duties, bank="timing-regression")
        lo, hi = measurement["elapsed_pulses"]
        assert lo < sum(duties[5:26]) < hi and hi-lo < .025


def test_no_phase_dephased_hand_and_impossible_rotation():
    for owner in (timing.SOURCE, timing.RECEIVER):
        _, _, _, _, swing = timing.chip(owner)
        parked = timing.clock_panel(owner, 3, 10, duty=0)
        assert parked["elapsed_pulses"][0] == 0
        assert parked["elapsed_pulses"][1] < .01
        half = timing.SHOTS//2
        with pytest.raises(ValueError, match="visibility"):
            timing.phase_span(owner, [[half, half]]*3)
        amplitude = round(swing*timing.SHOTS)
        with pytest.raises(ValueError, match="phase jump"):
            timing.phase_span(owner, [[half+amplitude, half], [half-amplitude, half]])


def test_timing_marks_on_the_same_native_field_history():
    for reverse, shared, delay in ((False, False, 1), (True, True, 0)):
        panels = timing.marker_panel(reverse, shared)
        pair = panels["paired"]
        assert pair["source"] == [(5, 1), (29, -1)]
        assert pair["receiver"] == [(5+delay, 1), (29+delay, -1)]
        assert pair["complete_pair"]
        assert panels["parked"]["receiver"] == []
        assert panels["missing_second"]["receiver"] == [(5+delay, 1)]
        assert panels["reversed_signs"]["receiver"] == [(5+delay, -1), (29+delay, 1)]
        assert all(not panels[name]["complete_pair"] for name in ("parked", "missing_second", "reversed_signs"))
    with pytest.raises(ValueError, match="Unidentified"):
        timing.decode_arrivals([Fraction(0), Fraction(2)], [Fraction(0), Fraction(1)])
    with pytest.raises(ValueError, match="no detected onset"):
        timing.decode_arrivals([0, 0], [0, 0])
