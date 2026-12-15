"""Check the stationary prediction without reading a moving eigenangle."""

from math import cos, exp, sin, sqrt

import numpy as np
import pytest

from . import ranging, reference as r, store_counts, transfer as t


@pytest.fixture(scope="module")
def result():
    return r.run()


def test_both_remote_predictions_and_failed_controls(result):
    for case in result["cases"]:
        for j, stop in enumerate(case["stationary"]):
            observed = 5*stop["gap"]*stop["positive"]
            contrast = 2.5*stop["gap"]*(stop["positive"]-stop["negative"])
            fit = case["one_branch"][j]
            for key, target in (("contrast", contrast), ("offset", stop["gap"]/2),
                                ("stationary_deposit", observed)):
                lo, hi = fit[key]
                assert lo < target < hi and hi-lo < 9e-7
            for reading in case["runs"]:
                pulse = reading["pulse"]
                answer = reading["answers"][j]
                s, p, k = pulse["success"], pulse["transfer"], reading["pitch"]
                assert min(pulse["flags"]) > 0
                assert abs(sum(pulse["flags"])-1) < 1e-13
                # One of the five cells' worth of weight waits on B at the ends.
                assert abs(pulse["flags"][2]-s*(1+4*s)/5) < 1e-13
                assert abs(sum(reading["spoiled"]["flags"])-1) < 1e-13
                assert abs(reading["spoiled"]["success"]-.5) < 1e-13
                ref = p*sin(k)/(2*sqrt(1-(1-p*(1-cos(k)))**2))
                assert abs(answer["reference"]-ref) < 2e-13
                assert abs(answer["stationary"]-contrast) < 1e-12
                lo, hi = answer["interval"]
                assert lo < contrast < hi and hi-lo < 7e-7
                for other in ("unweighted", "neutral", "marked"):
                    value = answer[other]
                    assert value is None or abs(value-contrast) > 5e-7


def test_fails_closed_when_error_obscures_speed(result):
    last = result["cases"][0]["runs"][-1]
    with pytest.raises(ValueError):
        r.uncertainty(last["records"][0], last["pulse"], 0, eps=.001)
    with pytest.raises(ValueError):
        r.uncertainty(last["records"][0], dict(last["pulse"], success=0.), 0)
    with pytest.raises(ValueError):
        r.uncertainty(last["records"][0], dict(last["pulse"], cuts=[[0., 0.]]), 0)
    value = r.uncertainty(last["records"][0], last["pulse"], 0)
    with pytest.raises(ValueError):
        r.fit(value, value)


def test_controlled_exchange_cost():
    guide = t.build(t.waves.wiring(False), -1)
    rng = np.random.default_rng(42)
    x = rng.normal(size=10)+1j*rng.normal(size=10)
    x /= np.linalg.norm(x)
    rho = np.outer(x, x.conj())
    for visit in (0, 1):
        for marked in (True, False):
            a, b, bills = r.port(guide, visit, rho, marked)
            h = guide.generator(visit)
            assert abs(sum(bills)-np.trace(h @ (a+b-rho))) < 1e-13
            assert np.linalg.eigvalsh(a)[0] > -1e-13
            assert np.linalg.eigvalsh(b)[0] > -1e-13
            assert abs(np.trace(a+b)-1) < 1e-13


def test_simulated_frequency_budget(result):
    sampled = store_counts.run()
    n, m = sampled["trials"], sampled["frequencies"]
    assert sum(len(row["counts"]) for row in sampled["cases"]) == m
    assert 2*m*exp(-2*n*sampled["epsilon"]**2) <= .001000001
    for row in sampled["cases"]:
        case = next(c for c in result["cases"] if c["field"] == row["field"])
        stop = next(x for x in case["stationary"] if x["pair"] == row["pair"])
        actual = 5*stop["gap"]*stop["positive"]
        contrast = 2.5*stop["gap"]*(stop["positive"]-stop["negative"])
        for lo, hi in (row["fitted"]["stationary_deposit"], row["stopped"]):
            assert lo < actual < hi
        for lo, hi in (*row["moving"], row["fitted"]["contrast"], row["stopped_contrast"]):
            assert 0 < lo < contrast < hi


def test_round_trip_geometry(result):
    for case, panel in zip(result["cases"], ranging.run()["cases"], strict=True):
        pulse = case["runs"][0]["pulse"]
        success = pulse["success"]
        p = success*pulse["transfer"]
        assert len(panel["records"]) == 24
        for row in panel["records"]:
            d = abs(t.waves.PATH.index(row["home"])-t.waves.PATH.index(row["relay"]))
            stay = success-p if row["symmetric"] else 1-p
            assert abs(row["arrivals"][d-1]-p**d) < 1e-13
            assert abs(row["returns"][d]-p**(2*d)*stay) < 1e-13
            assert row["returns"][d] > .00059
            assert ranging.fronts(row) == (d, 2*d+1)
            assert ranging.fronts(row, .00049) == (d, 2*d+1)
            assert ranging.fronts(row, .00001) == (d, 2*d+1)
