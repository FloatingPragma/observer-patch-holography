"""Cross-check the exit integral, the clock assumption and the v4 speed test."""

from math import acos, cos, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import current_clock as native
from . import detector, read, return_clock as r, rim


def test_each_time_and_bearing_against_shell_integration():
    # Integrate over radius first, in place of solving a turn for each chord.
    for strength in (0., .2, .4):
        for ratio in (0., .25, .48, .5):
            def shell(x):
                h = 1+strength*x**2*(1-x**2)
                u = sqrt(1-ratio)
                f = sqrt(1-ratio*h*h)/u
                t = 4*x*x*f/u/r.LIMIT
                return [pi*x/u/r.LIMIT, t, t*sqrt(ratio)*h*h, t*sqrt(ratio)*h,
                        4*x*x*f**3/(2*pi)]

            expected = [quad(lambda x: shell(x)[i], 0, 1, epsabs=1e-12)[0] for i in range(5)]
            np.testing.assert_allclose(r.rates(strength, ratio), expected, atol=1e-11, rtol=0)


def test_uniform_weights_are_needed_and_clocks_can_disagree():
    a, b = [r.rates(.4, q) for q in (0., .5)]
    assert abs(a[0]/b[0]-sqrt(.5)) < 1e-12
    assert abs(a[1]/b[1]-sqrt(.5)) > .04
    assert abs(b[2]-b[3]) > .01
    u = np.linspace(.001, .999, 47)
    times = r.paths(u, 0., .5, 64)
    np.testing.assert_allclose(times[0], 2*np.sqrt(2*(1-u*u)), atol=1e-12, rtol=0)
    np.testing.assert_allclose(times[1:], np.tile(times[0]/sqrt(2), (2, 1)), atol=1e-12)


def test_blind_mass_and_volume_and_the_counterfeit_clock():
    rows, raw = r.replay()
    for row in rows:
        lo, hi = row["mass"]
        assert lo < row["input"] < hi and hi-lo < 1e-5
        assert row["matches"] and not row["repeat_matches"]
        volume = row["volume"]
        curved = row["tracer"] != "varying"
        strength = row["strength"] if curved else 0.
        true = quad(lambda x: 3*x*x*(1+strength*x*x*(1-x*x))**3, 0, 1)[0]
        assert volume["lower"] <= true <= volume["calibrated_upper"]

    for i in (3, 9):
        fixed, flat, misleading = [x["volume"] for x in rows[i:i+3]]
        assert fixed["lower"] > flat["calibrated_upper"] > 1
        assert flat["lower"] < 1 < misleading["lower"]
        panel, other, fake = [x["records"] for x in raw[i:i+3]]
        np.testing.assert_array_equal(panel["uniform"], other["uniform"])
        np.testing.assert_array_equal(panel["survey"][[0, 1, 3, 4]],
                                      other["survey"][[0, 1, 3, 4]])
        np.testing.assert_array_equal(panel["survey"], fake["survey"])
        with pytest.raises(read.Unresolved):
            r.infer(dict(panel, failures=1), rim.STEP)
        with pytest.raises(read.Unresolved):
            r.weigh(panel["uniform"][[0, 1, 1]], rim.STEP)
        scaled = r.weigh(panel["uniform"][:3], 2*rim.STEP)
        np.testing.assert_allclose(scaled["mass"], 2*rows[i]["mass"])


def test_volume_bounds_for_unrelated_lapse_and_tracer_profiles():
    rng = np.random.default_rng(411)
    for _ in range(120):
        # Discrete positive mixtures also test the inequalities without a ball.
        u = rng.uniform(.58, .92)
        weights = rng.dirichlet(np.ones(6))
        lapse = rng.uniform(.9, 1.1, size=6)
        h = rng.uniform(.72, 1.18, size=6)
        f = np.sqrt(1-(1-u*u)*h*h)/u
        t = 1.2
        j = 1.31
        prob = np.array([t/r.LIMIT, t*(weights @ f)/(u*r.LIMIT),
                         t*sqrt(1-u*u)*(weights @ (f*h*lapse))/(u*r.LIMIT),
                         j/(2*pi), j*(weights @ (f**3))/(2*pi)])
        counts = np.column_stack((np.full(5, detector.TRIALS),
                                  np.rint(prob*detector.TRIALS).astype(np.int64)))
        result = r.volume(counts, (u-1e-6, u+1e-6))
        truth = 3*j/4*(weights @ (lapse**3))
        assert result["lower"] <= truth <= result["calibrated_upper"]


def test_direct_clock_current_excludes_a_common_continuum_price():
    rows, raw = native.replay()
    assert len(rows) == 4
    for result, record in zip(rows, raw, strict=True):
        assert not result["common"] and result["matches"]
        # Reconstruct the slope independently from the one-sweep clock.
        points = []
        for (a, b), returns in zip(record["currents"], record["frequencies"], strict=True):
            z = sqrt((5*sum(returns["returns"][0])-1)/2)
            v = 5*(b-a)
            points.append((1/sqrt(1-v*v/record["neutral"]), acos(z)))
        for (ga, wa), (gb, wb), (lo, hi) in zip(points[:-1], points[1:],
                                                 result["prices"], strict=True):
            assert lo < (wb-wa)/(gb-ga) < hi
        gap = result["prices"][1][0]-result["prices"][0][1]
        assert gap > (6e-5 if result["field"] == -1 else .0018)
        assert result["predicted"][1]-result["predicted"][0] < 3e-7


def test_common_price_control_with_an_unknown_phase_offset():
    # On a continuum curve the slopes agree even with this nonzero offset.
    velocities = [.1, .2, .3]
    currents = [[.1, .1+v/5] for v in velocities]
    prices = [.06/sqrt(1-2*v*v)+.02 for v in velocities]
    clocks = [dict(fringes=[.39], returns=[[.2, cos(w)**2/5, cos(w)**2/5],
                                           [.2, cos(2*w)**2/5, cos(2*w)**2/5]])
              for w in prices]
    result = native.compare(currents, clocks, .5, .5)
    assert result["common"] and read.intersects(*result["prices"], [.06, .06])
    assert not read.intersects(*result["gap"])
    clocks[1]["fringes"][0] = .2
    with pytest.raises(read.Unresolved):
        native.compare(currents, clocks, .5, .5)
    currents[0][1] = -1.
    with pytest.raises(ValueError):
        native.compare(currents, clocks, .5, .5)
