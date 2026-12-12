"""Independent carrier calculation, sampling bounds and falsifying inputs."""

from itertools import product
from math import asin, cos, exp, hypot, sin, sqrt

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    recoil_clock as rc, speed_shell as scale,
)


def test_open_readings_and_resolved_calibration():
    # The open-path propagation uses all 66 sites. Here use two bulk components.
    m = 1/24
    for gain, n in product((1., .5), scale.HOLDS):
        q = n/18
        t = gain*sin(q)
        e = hypot(t, m)
        assert t/e*sin(3*e)**2 > .012
        k, v = rc.reading(n, False, gain, rc.Meter())
        assert k == pytest.approx(e-m, abs=1e-10)
        assert v == pytest.approx(gain*cos(q)*t/e, abs=1e-10)


def test_count_budget():
    r = 5e-6
    assert 2*36*exp(-2*scale.BATCHES*rc.SHOTS*r*r) < .01
    angle = asin(sqrt(2)*(r + 1e-10)/.012)/2
    assert 2*angle + 33*r + 1e-10 < scale.V_RADIUS
    assert (asin(2*angle**2 + 1e-10) + asin(2*sqrt(2)*r/.999))/3 < scale.K_RADIUS


def test_recovery_and_exclusion_from_simulated_records():
    record = scale.run()
    for panel in record["panels"]:
        gain = panel["gain"]
        assert len(panel["counts"]) == 18
        assert all(0 <= n <= record["accepted"] and f >= 0 for n, f in panel["counts"])
        result = panel["inference"]
        for key, expected in (("edge", 1/24), ("exchange", gain),
                              ("inertia", 1/(24*gain**2))):
            lo, hi = result[key]
            assert lo < expected < hi
        a, b = result["speed_at_four"]
        assert a < panel["readings"][2][1] < b
        assert result["speed_compatible"]
        assert result["rest_disjoint"]
        assert result["rest_12"][0] > result["rest_24"][1]
        # Independent exclusion at the separating rest energy 0.038.
        x, y, z = panel["readings"]
        for sign, (k, u), (l, v) in ((1, x, y), (-1, y, z)):
            k -= sign*float(scale.K_RADIUS)
            l += sign*float(scale.K_RADIUS)
            u += sign*float(scale.V_RADIUS)
            v -= sign*float(scale.V_RADIUS)
            r = .038
            ratio = (1-(r/(r+l))**2)/(1-(r/(r+k))**2)
            assert sign*((v/u)**2 - ratio) > 0


def test_genuine_shell_is_retained_and_breaks_guide_forecast():
    mass = .04
    readings = [(k, sqrt(1-(mass/(mass+k))**2)) for k in (.027, .077, .183)]
    result = scale.infer(readings)
    assert not result["rest_disjoint"]
    assert not result["speed_compatible"]
    for key in ("rest_12", "rest_24"):
        lo, hi = result[key]
        assert lo < mass < hi


def test_degenerate_or_unresolved_pair_has_no_fit():
    for k, v in ((0., .1), (.05, .2), (.051, .4)):
        with pytest.raises(ValueError):
            scale.infer([(.05, .2), (k, v), (.1, .6)])
