"""Cross-check the synthetic bearing instrument from turning roots and shell integrals."""

from math import log, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from ....openwave.row_26 import timelike_volume as chord
from . import detector as d, read, rim, source, survey


def test_independent_regularization_of_turns():
    for q in (0., 1/3, .5):
        for b in (.125, .52, .87):
            angle = chord.chord(.4, q, b)[1]
            assert abs(angle-rim.bearing(b, .4, q)) < 1e-10
    for invalid in (0., 1., -1., np.nan):
        with pytest.raises(ValueError):
            rim.bearing(invalid, .4, .25)


def test_second_moment_directly_from_the_profile():
    for mass in (source.spectrum(8)[0]*256, .25):
        for strength in (.2, .4, 0.):
            for j in range(4):
                q = (mass/(rim.START+j*rim.STEP))**2
                predicted = .25-q/(1-q)*(strength/12+strength**2/120)
                assert abs(rim.rate(strength, q)-predicted) < 1e-10


def test_three_increments_and_null_controls():
    reports, counts = rim.replay()
    assert len(reports) == 6
    for row, raw in zip(reports, counts, strict=True):
        if not row["strength"]:
            assert "unresolved" in row
            continue
        assert row["mass"][0] < row["injected"] < row["mass"][1]
        assert row["start"][0] < rim.START < row["start"][1]
        assert row["held"]["match"] and not row["missed"]["match"]
        # A change in the energy ruler rescales both estimates without moving the prediction.
        other = rim.infer(raw["records"][:4], 2*rim.STEP)
        np.testing.assert_allclose(other["mass"], 2*np.array(row["mass"]))
        assert other["predicted"] == row["predicted"]
    with pytest.raises(read.Unresolved):
        rim.infer(np.tile([d.TRIALS, d.TRIALS//4], (4, 1)), rim.STEP)
    with pytest.raises(ValueError):
        rim.infer(counts[0]["records"][:4], 0.)


def test_all_angular_probabilities_and_depth_inversion():
    a = survey.SINES
    for q in (0., (source.spectrum(8)[0]*256/rim.START)**2):
        def w(x):
            return x*sqrt((1-q*rim.profile(x, .4)**2)/(1-q))

        radii = [brentq(lambda x: w(x)-b, 0, 1, xtol=1e-14) for b in a]
        expected = -np.log(radii)/(2*np.arccosh(1/a))
        np.testing.assert_allclose(survey.curves(.4, q), expected, atol=1e-10, rtol=0)


def test_flat_geometry_with_a_position_dependent_rest_energy():
    # In a flat ball take mass(x)/E = sqrt(q)*N(x). Integrate Hamilton's
    # equations, using optical radius as variable. No redshift in this control.
    for q in (1/3, .5):
        for b in (.35, .76):
            angular = b*sqrt(1-q)

            def radial_squared(x):
                return 1-q*rim.profile(x, .4)**2-(angular/x)**2

            turn = brentq(radial_squared, b/2, 1, xtol=1e-15)

            def arc(t, angle):
                x = turn+(1-turn)*t*t
                speed = sqrt(radial_squared(x))
                return 4*(1-turn)*t/speed*(angular/x**2 if angle else 1)

            measured = [quad(arc, 0, 1, args=(angle,))[0] for angle in (False, True)]
            np.testing.assert_allclose(measured, chord.chord(.4, q, b), atol=1e-8, rtol=0)


def test_shape_and_held_clock():
    result, raw = survey.replay()
    shape = 3*quad(lambda x: x*x*rim.profile(x, .4)**3, 0., 1.)[0]
    assert 1.19 < result["shape"][0] < shape < result["shape"][1] < 1.27
    assert 1.09 < result["lapse"][0] < 1.1 < result["lapse"][1] < 1.11
    assert 0 < result["tail_bound"] < .017
    assert raw["scans"].size < read.BUDGET
    broken = raw["scans"].copy()
    broken[0, 0, 1] = 0
    with pytest.raises(read.Unresolved):
        survey.survey(raw["prices"], broken, rim.STEP)
    # Opposite sides of the same selected depth give a monotonicity check.
    with pytest.raises(ValueError):
        survey.inverse(raw["scans"][0, :-1], np.array([log(2)/2]))
