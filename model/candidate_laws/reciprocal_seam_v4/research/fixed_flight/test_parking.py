"""Check both new records and the observational ambiguity they resolve."""

import json
from math import sqrt

import numpy as np
import pytest

from ....reciprocal_seam.electric import swap_term
from ...dynamics import PHASE_DENOMINATOR, RATE
from ..matched_supply.rail import Rail
from . import circuit, parking, plan, reversal


def test_independent_delay_and_work():
    result = parking.run()
    json.dumps(result, allow_nan=False)
    assert len(result["rows"]) == 8
    for row in result["rows"]:
        a, b = [9*k/PHASE_DENOMINATOR for k in row["setting"]]
        z = RATE*(1-sqrt((1+1/sqrt(5))/2))
        motion = row["motion"]["fit"]["price"]
        mean = row["corrected"]["mean"]
        assert motion[0] < z+(a-b)/2 < motion[1]
        assert mean[0] < (a+b)/2 < mean[1]
        estimate = row["corrected"]["price"]
        assert estimate[1]-estimate[0] < .015
        for interval in (row["delay"], row["bill"]["total"]):
            assert estimate[0] < interval[0] < z+a < interval[1] < estimate[1]
        for key in ("reversal", "repaired"):
            record = row[key]
            assert record["motion"][0] < z+(a-b)/2 < record["motion"][1]
            assert record["mean"][0] < (a+b)/2 < record["mean"][1]
            lo, hi = record["price"]
            assert hi-lo < (.012 if key == "reversal" else .020)
            for interval in (row["delay"], row["bill"]["total"]):
                assert lo < interval[0] < interval[1] < hi
        assert row["drift_fit"]["price"][1] < -.08
        if a or b:
            assert motion[1] < row["bill"]["total"][0]-.03
        assert row["false_price"]["price"][0] > z+a+.24
        assert abs(row["switches"]["added"]-(z+a)) < 1e-10
        assert abs(row["switches"]["blank"]-24*plan.SIZE*(b-RATE)) < 1e-9


def test_same_motion_and_changed_work():
    high, low = Rail(1).states
    f = swap_term(*low.stocks[:2], low.fields[0])
    assert (f.left, f.right, f.flux) == (*high.stocks[:2], high.fields[0])
    delta = (high.cost-low.cost)/PHASE_DENOMINATOR
    for side in range(2):
        h = circuit.route(side)
        u = circuit.Release(h).waves
        v = circuit.Release(parking.engage(h, (1, 1))).waves
        for t, (a, b) in enumerate(zip(u, v, strict=True)):
            assert np.max(abs(a-np.exp(1j*t*delta)*b)) < 1e-11


def test_clock_stops_at_zeros_and_phase_cuts():
    n = plan.TRIALS
    with pytest.raises(ValueError, match="Unresolved"):
        parking.lag([n//2, n//2])
    with pytest.raises(ValueError, match="branch cut"):
        parking.lag([n//2-n//100, n//2])
    with pytest.raises(ValueError, match="transfer"):
        parking.lag([n//2+n//100, n//2], wave=[n, n//2])
    with pytest.raises(ValueError, match="contrast"):
        reversal.contrast(np.ones((2, 4, 2), int))
    with pytest.raises(ValueError, match="monotone"):
        reversal.invert(0., 1.6, .82)
