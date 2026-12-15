"""Distinguish a storage gap from a mass inferred using the balanced dispersion."""

from math import hypot

import numpy as np
import pytest

from ..native_pairs import clocks
from . import forecast, kinetic, kinetic_plan, remote, remote_plan


def test_weak_clocks():
    plan = kinetic_plan.forecast_lines(forecast.plan()["calibration"])
    data = kinetic.sample(plan)
    for r, prediction in zip(data["rows"], plan["rows"], strict=True):
        a, b = r["static"]
        assert a-prediction["width"] < prediction["rest"] < b+prediction["width"]
        if r["mask"] == 7:
            assert a < 0 < b
            with pytest.raises(ValueError):
                clocks.phase((np.array(r["split"])+1)/2, 1, data["error"])
            continue
        x, y = r["moving"]
        assert x-prediction["width"] < prediction["moving"] < y+prediction["width"]
        l, h = r["inferred"]
        if r["mask"] == 0:
            assert l < a < b < h
        elif r["mask"] == 2:
            assert 0 < l < h < a
        else:
            assert a < 0 < b < l < h


def test_remote_inference():
    cal = forecast.plan()["calibration"]
    k = kinetic_plan.weak_rate(cal)["impulse"]
    predicted = remote_plan.forecast(cal["gain"], k)
    local = remote.compare(predicted)
    assert len(local["rows"]) == 11
    for observed, row in zip(local["rows"], predicted["rows"], strict=True):
        assert observed["agreed"]
        assert row["cofactor"][1] < 0
        lo, hi = row["remote"]
        assert hi-lo < .0021
        assert lo < observed["reading"][0] < observed["reading"][1] < hi
        a, b = row["local"]
        assert b < lo or hi < a
    with pytest.raises(ValueError, match="singular"):
        remote_plan.infer((0., 0.), (0., 0.), (.7, .8), (0., 0.))


@pytest.mark.parametrize("g", [.1, .7, 1.])
def test_rank_one_obstruction(g):
    # This calculation uses a direct Hermitian eigensolver on the four-dimensional block.
    def contact(d):
        return np.array([[g, -g], [-g, g+d]])

    for a in (0., .2, .5):
        for b in (0., .2, .5):
            m = np.linalg.eigvalsh(contact(a))[0]
            for k in (.04, .8):
                c = k*np.eye(2)
                h = np.block([[contact(a), c], [c, -contact(b)]])
                x = hypot(m, k)
                e = np.linalg.eigvalsh(h)[2]
                obstruction = (b-a)*(x-m)*(m*m-2*g*g)
                assert abs(np.linalg.det(x*np.eye(4)-h)-obstruction) < 1e-11
                if a == b:
                    assert abs(x-e) < 1e-11
                else:
                    assert (x-e)*(b-a) > 0
