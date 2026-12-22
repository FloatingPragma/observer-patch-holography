"""Reproduce the six comparisons and test the reader on analytic controls."""

from cmath import exp
import json
from math import floor, pi, sqrt

from flint import arb, ctx
import pytest

from . import dual, far_runs


def contains(rows, value):
    return any(lo <= value <= hi for lo, hi in rows)


def test_archived_dual():
    report = dual.report()
    assert report == json.loads((far_runs.HERE / "dual.json").read_bytes())
    assert report["settlements"] == 288
    for key, row in report["results"].items():
        assert len(row["branches"]) == 16
        assert contains(row["dual"], 0)
        assert all(-0.004993 < lo <= hi < 0.004993 for lo, hi in row["dual"])
        if key.startswith("10,"):
            assert contains(row["triplet_only"], 4)
            assert row["reflection_floor_rad"] > 0.29145
            assert row["added_winding_floor_rad"] > 0.01014
            assert row["dual"] == row["extended"]
        else:
            assert contains(row["triplet_only"], 0.18)
    # Retain unresolved branches, including disconnected sets near zero.
    assert len(report["results"]["12,1"]["dual"]) == 2
    assert contains(report["results"]["12,-1"]["extended"], 23.93)
    assert contains(report["results"]["12,0"]["extended"], 35.882)


def probes(periods, field):
    """Direct amplitude under a supplied duration, with no inversion formulas."""
    def bracket(p):
        lo = floor(p*4096)/4096
        return lo, lo+1/4096

    a, rho = (5-sqrt(5))/10, (3+sqrt(5))/2
    slow = a + (1-a)*exp(-1j*periods*pi/6)
    fast = 1j*exp(1j*(field-rho*periods*pi/6))
    return bracket(abs(slow-fast)**2/4), bracket(abs(slow+fast)**2/4)


@pytest.mark.parametrize("difference", (0, 0.27, 4, -4, 12, -12, 24, -36))
def test_alias_and_motion_controls(difference):
    # All inputs are positive durations. The reflected four-period cases
    # and the added windings have the same opposed sum as a zero difference.
    base = 10 if difference >= 0 else 50
    stay, trip = probes(base+difference, 0.8), probes(base, 1.56)
    with ctx.workprec(128):
        row = dual.infer(stay, trip, arb(0.76, 1e-9))
        assert contains(row["extended"], difference)
        if difference:
            assert not contains(row["dual"], 0)
        if difference in (4, -4, 12, -12, 24, -36):
            assert contains(row["triplet_only"], 0)
        if difference == 4:
            assert not dual.infer(stay, trip, arb(0.44, 1e-9))["dual"]


def test_slope_and_unresolved_angle():
    with ctx.workprec(128):
        for t in (-2.9, -2, 0, 1, 2.9):
            period, h = arb(t), arb("1e-8")
            derivative = (dual.advance(period+h)-dual.advance(period-h))/(2*h)
            expected = dual.slope((period*arb.pi()/6).cos())
            assert abs(derivative-expected) < 1e-14
        with pytest.raises(ValueError, match="unresolved contrast angle"):
            dual.phase_data((1-2**-12, 1), (0, 2**-12))
