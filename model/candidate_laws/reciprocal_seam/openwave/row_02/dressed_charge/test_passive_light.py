"""Audit the work floor independently of the light inference and sector solver."""
from fractions import Fraction
from itertools import product
from math import cos, sin, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import marker_turn as marker, passive_light as p


def test_full_receiver_minima():
    data = p.run()
    shifts = marker.wiring()
    all_modes = np.hstack([np.linalg.eigvalsh(marker.sector(shifts, q)) for q in range(20)])
    assert len(p.levels()) == len(set(np.round(all_modes, 9))) == 26
    ordinary = np.linalg.eigvalsh(marker.sector(shifts, 0))
    assert len(p.levels(True)) == 4
    low, high = 4*sqrt(2)/3, sqrt(203)/6
    for route, price in (("AB", 1/28), ("AC", 25/112), ("BC", 3/16)):
        for name, modes in (("ordinary", ordinary), ("coupled", all_modes)):
            floor = min(np.min(abs(modes+sign*price+j*low+k*high-i))
                        for sign, i, j, k in product((-1, 1), (low, high), range(4), range(4)))
            lower, upper = map(Fraction, data[route][name]["bound"])
            assert .009 < lower <= floor+1e-14 and upper >= floor-1e-14
            assert upper-lower < Fraction(1, 10**10)
    with pytest.raises(ValueError, match="match"):
        p.nearest(Fraction(0), [(Fraction(0), Fraction(0))])


def test_six_transitions_and_order_controls():
    # Build the free input and output phases directly in a two-level
    # comparison. Normalize the tag amplitude before recombining the clock.
    records = p.source()
    for name, row in p.run().items():
        price = float(Fraction(records[name]["price"]))
        lo = 1 if name == "AB" else (7+4j*sqrt(2))/9
        hi = (11+1j*sqrt(203))/18
        for direction, initial, final in (("down", hi, lo), ("up", lo, hi)):
            r = row[direction]
            unit = final/initial*complex(cos(price/3), sin(price/3))
            power = r["joint"]
            assert r["rms_floor"] > .003 and r["clock_floor"] > .0017
            assert abs(sqrt(power)*abs(unit-1)-r["clock_floor"]) < 1e-13
            closed = power*abs((1-unit**p.DEPTH)/(1-unit)/p.DEPTH)**2
            assert abs(closed-r["coherent"]) < 1e-15
            assert 0 < closed < r["recorded"] < power
            # A support that pays both differences restores the joint rate.
            assert abs(p.window(0, p.DEPTH)-1) < 1e-14
    with pytest.raises(ValueError):
        p.window(0, 0)


def test_quartic_radicals():
    # All receiver roots live in Q(sqrt(5), sqrt((5+sqrt(5))/2)).
    s = p.sp.sqrt(5)
    u = p.sp.sqrt((5+s)/2)
    v = s/u
    for t in (u, v):
        assert p.sp.simplify(t**4-5*t**2+5) == 0
        assert p.sp.simplify((s*t)**4-25*(s*t)**2+125) == 0
    for t in ((1+s)*u/2, (s-1)*v/2):
        assert p.sp.simplify(t**4-10*t**2+5) == 0
    assert p.sp.simplify(u**2*(5-s)/2) == 5
