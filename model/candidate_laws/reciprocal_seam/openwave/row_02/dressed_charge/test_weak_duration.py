"""Audit the charge records, equal-duration quadratures and active phase ambiguity."""

import cmath
from math import pi, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_duration as d


def test_storage_and_return_records():
    # Physical order H,A,B,Z. The two middle charges agree on the first
    # pair of alternatives and the recorded third is also restored.
    for initial in ((0, 6, 0, 0), (4, 5, 0, 0), (5, 4, 0, 0)):
        for parked in (False, True):
            stocks = list(initial)
            field = {(0, 1): -1, (1, 2): 5, (0, 3): -2}

            def execute(edges):
                for i, j in edges:
                    term = swap_term(stocks[i], stocks[j], field[i, j])
                    stocks[i], stocks[j] = term.left, term.right
                    field[i, j] = term.flux

            route = [(0, 1), (1, 2), (0, 1)] if parked else []
            execute(route)
            assert stocks[1] == initial[1]
            assert stocks[2 if parked else 0] == initial[0]
            if initial[0] != 5:
                assert list(field.values()) == [-1, 5, -2]
            execute([(0, 3), (0, 3)])
            execute(route)
            assert tuple(stocks) == initial
            assert list(field.values()) == [-1, 5, -2]


def test_two_native_compilations_and_matched_analyser():
    raw = d.split.native.calibrated_turns()[0]
    np.testing.assert_allclose(d.pulses()[1:], raw, atol=1e-13)
    for i in range(0, 24, 2):
        np.testing.assert_allclose(np.linalg.matrix_power(raw[i], 11), raw[i+1], atol=1e-13)
    for sign, u in zip((1, -1), d.analysers(), strict=True):
        a = (1+2j*sign)/sqrt(5)
        np.testing.assert_allclose(u, np.diag([a, a.conjugate()]), atol=1e-13)
    for k in ("compact", "expanded", "flip", "swap"):
        assert d.units(k) == 12
        np.testing.assert_allclose(d.matrix(d.WORDS[k]),
                                   (-1 if k == "flip" else 1)*np.eye(2), atol=1e-13)


def direct(lag):
    # Independent three-word echo with the signed strict column made bright.
    a = 1/sqrt(2)
    j = np.array([[0, a, a], [a, .5, -.5], [a, -.5, .5]])
    bins = np.zeros((2, 2, 2, 3))
    for k, sign in enumerate((1, -1)):
        phase = (1+sign*2j)/sqrt(5)*cmath.exp(-1j*lag)
        for h, first in enumerate((1, -1)):
            for flag, x in enumerate(([a, first*phase/2, 0], [0, 0, -first/2])):
                bins[k, h, flag] = abs(j@x)**2/2
    return bins


def test_independent_likelihood_and_mark_control():
    for key in d.WORDS:
        for away in (True, False):
            p = d.probabilities(key, away, weak=.17, recorder=-.32, cost=.01)
            angle = -.32+12*(.17*pi/6+.01)
            if not away:
                angle += .17*pi/6*d.units(key)+.01*len(d.WORDS[key])
                angle -= cmath.phase(d.matrix(d.WORDS[key])[0, 0])
            np.testing.assert_allclose(p, direct(angle), atol=1e-13)
            z = d.fringe([d.split.score(x) for x in p])
            assert abs(z-cmath.exp(1j*angle)) < 1e-13
            marked = d.probabilities(key, away, weak=.17, marked=True)
            z = d.fringe([d.split.score(x) for x in marked])
            with pytest.raises(ValueError, match="No resolved phase"):
                d.quadrant(z, 1.e-12)


def test_separate_gain_and_apparatus_equivalence():
    for key in d.WORDS:
        for away in (True, False):
            for x in (-.12, .07, 7/32):
                true = d.probabilities(key, away, weak=x, recorder=.33, cost=.018)
                trial = d.probabilities(key, away, current=x, switch=x, recorder=.33, cost=.018)
                np.testing.assert_allclose(true, trial, atol=1.e-14)
                probe = d.probabilities(key, away, current=x, recorder=.33, cost=.018)
                if key == "swap" and not away:
                    assert abs(true-probe).max() > .01
                else:
                    np.testing.assert_allclose(true, probe, atol=1.e-14)


def test_counts_prediction_and_spatial_hand():
    data = d.run()
    for key, bank in data["clocks"].items():
        target = pi/6*(1 if key == "one" else d.units(key))
        assert bank["duration"][0] <= target <= bank["duration"][1]
    raw = data["native"]["raw_cosine"]
    assert raw["expanded"][0] > .9999 and raw["flip"][1] < -.9999
    for name, rate in (("native", 0), ("drift", 0), ("first", 3/32), ("shifted", 7/32),
                       ("only_current", 7/32), ("both_controls", 7/32)):
        row = data[name]
        assert row["rate"][0] < rate < row["rate"][1]
        assert row["instruction"][0] < (.01 if name != "native" else 0) < row["instruction"][1]
        for k, expected in row["predicted"].items():
            measured = row["phases"][k]
            overlap = max(expected[0], measured[0]) <= min(expected[1], measured[1])
            assert overlap == (k != "swap" or name != "only_current")
        for a, b in row["records"].values():
            for record in (a, b):
                assert np.all(np.array(record["counts"]).sum(axis=(1, 2, 3)) == d.TRIALS)
    assert data["only_current"]["exchange"][1] < .00001
    assert data["first"]["rate"][1] < data["shifted"]["rate"][0]
