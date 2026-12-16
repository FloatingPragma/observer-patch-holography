"""Check both source arms and the field work without a two-branch fit."""

import numpy as np
import pytest
from scipy.linalg import expm

from .... import survey
from ....bulk import repeat
from ..matching import detector
from . import crossing, pulse, release, residual, single


def test_switch_and_signed_discrepancy():
    for record in pulse.run()["homes"].values():
        normal = record["original"]
        for tests in normal.values():
            for reading in tests.values():
                assert reading["gap"] > 0 and min(reading["margin"]) > 0
                assert abs(sum(reading["cost"].values())-reading["switch"]) < 1e-12
        for arm in ("add", "remove"):
            lo, hi = normal[arm]["stop"]["interval"]
            assert lo < .027749072 < hi < 1/36
            assert np.max(normal[arm]["undo"]["transfers"]) < 1e-12
            assert max(record["shift"][arm]["stop"]["margin"]) < 0
        assert normal["pair"]["stop"]["words"][pulse.PAIR] > .9999998
        assert normal["pair"]["undo"]["words"][pulse.START] > .999999999
        assert normal["pair"]["stop"]["switch"] < -5e-5
    with pytest.raises(ValueError):
        pulse.infer([0, 0, 0], 0, [0., 1.])


def test_occupied_signs_against_every_minor():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    price = np.linalg.norm(crossing.emulator(pattern))
    for shift in (0., 1/108):
        for mode, live in pulse.MODES.items():
            h = np.diag([1/36, price+shift, -1/36, -price+shift])
            h[0, 1] = h[1, 0] = live[0]*np.pi/64
            h[2, 3] = h[3, 2] = live[1]*np.pi/64
            u = expm(-17j*h)[:, (0, 3)]
            probabilities = [abs(np.linalg.det(u[list(pair)]))**2 for pair in pulse.fork.WORDS]
            result = pulse.experiment(pattern, shift, mode, 17)
            np.testing.assert_allclose(result["words"], probabilities, rtol=0, atol=1e-13)
            for k, enabled in enumerate(live):
                if enabled:
                    p = result["transfers"][k]
                    work = -release.G*result["contrast"][k]
                    assert abs(work/p+1/36-price-(-1)**k*shift) < 1e-12


def test_periodic_field_account():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    for L in (1, 2, 3, 4):
        n = L**3
        state = residual.rest(pattern, L, 1/36)
        h = n*detector.operator(pattern, L, np.zeros(3), "matching")
        levels, vectors = np.linalg.eigh(h)
        column = vectors[:, 2*n]
        price = (abs(column[2*n:2*n+2])**2-abs(column[:2])**2).sum()*n/36
        a, b = state["rail"]
        predicted = state["retained"]*36*(b*b-a*a)*state["energy"]**2
        assert abs(levels[2*n]-state["energy"]) < 1e-12
        assert abs(price-predicted) < 1e-12


def test_finite_leakage_and_work():
    rows = single.run()["sizes"]
    assert rows[1]["defect"] < 1e-13
    assert rows[1]["results"][64]["transfer"] < 1e-12
    trial = rows[2]
    assert .024 < trial["defect"] < .025
    for stop in (32, 64):
        record = trial["results"][stop]
        assert record["transfer"]-record["mode"] > .003
        account = record["cost"]
        assert abs(account["electric"]+account["kinetic"]+account["donor"]
                   -account["switch"]) < 1e-11
    assert .0092 < trial["results"][64]["transfer"] < .0093
