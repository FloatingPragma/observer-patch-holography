"""Reconstruct the electric reversal independently of the motion reader."""

import json

import numpy as np
import pytest

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip.contact import Tip
from ..matched_supply.rail import Rail
from ..port_crossings import occupied
from ..port_motion import handover
from . import compensation


def test_rail_writes_and_complete_contact_reversal():
    rail = Rail(1)
    for middle in (0, 1):
        for bias in (-2, -1, 0, 1, 2, 3):
            tip = Tip(np.arange(2), middle, bias, 3)
            a, b = tip.fields
            if bias == 0:
                assert rail.move(middle, a, b) == 1-middle
                assert rail.move(1-middle, b, a) == middle
            else:
                assert rail.move(middle, a, b) is None
                assert rail.move(1-middle, b, a) is None
            assert tip.delta.sum()+rail.states[1-middle].cost == rail.states[middle].cost
    for side in (0, 1):
        h = occupied.guide(side, settings=(0, 0, 0))
        sym = np.kron(np.diag([1, -1, 1]), handover.SWAP)
        shift = np.kron(np.diag([1, -1, 1]), np.eye(24))*9/PHASE_DENOMINATOR
        assert np.linalg.norm(compensation.supplied(h, 2)-sym @ h @ sym+shift) < 1e-12
        zero = compensation.supplied(h, 1)
        assert np.linalg.norm(sym @ zero @ sym-zero) < 1e-12


def test_opposite_fields_and_meter_sign():
    result = compensation.run()
    json.dumps(result, allow_nan=False)
    coupling = RATE*np.sqrt((1+1/np.sqrt(5))/2)
    assert len(result["rows"]) == 2
    for row in result["rows"]:
        assert abs(row["success"]+row["refusal"]-1) < 1e-12
        assert .999 < row["success"] < .9991
        assert row["rejected_work"] > .0014
        x, y = row["forecast"]
        assert x < RATE-coupling < y and y-x < 1e-8
        trials = row["trials"]
        assert set(trials) == {0, 1, 2}
        assert sum(trials[k]["fit"]["price"][1] for k in (0, 2))/2 < x-.001
        for n, trial in trials.items():
            d = (1-n)*9/PHASE_DENOMINATOR
            expected = RATE+d/2-np.hypot(coupling, d/2)
            a, b = trial["fit"]["price"]
            assert a < expected < b and b-a < 1.2e-8
            assert trial["ramp"]["leak"] < 5e-7
            assert abs(trial["admission"]["addition"]["receiver"]-expected) < 1e-10
            for record in trial["readings"]:
                e = np.hypot(expected, np.sqrt(2)*RATE*record["strength"])
                lo, hi = record["angle"]
                assert lo < e < hi
        # All comparisons include the original input, even the refused arm at n=1.
        original = trials[0]["admission"]["addition"]["initial"]
        assert len(row["bills"]) == 5
        for n, bill in enumerate(row["bills"]):
            a, b = bill["work"]
            cost = original+row["change"][n]
            if n == 1:
                cost = (cost-row["rejected_work"])/row["success"]
            assert a < cost < b
            assert sum(bill["clicks"][2+n:]) == 0
            if n >= 3:
                lo, hi = row["extra"][n-3]
                assert lo < cost < hi
                if n == 3:
                    assert min(a, lo) > .029
                else:
                    assert max(b, hi) < -.014
            else:
                assert a < trials[n]["fit"]["price"][0] < trials[n]["fit"]["price"][1] < b


def test_reader_refuses_incompatible_records():
    other = dict(price=[.12, .13], gain=[.71, .72])
    for record in (dict(price=[.07, .08], gain=[.73, .74]),
                   dict(price=[.70, .71], gain=[.71, .72]),
                   dict(price=[-.1, .1], gain=[.71, .72])):
        with pytest.raises(ValueError):
            compensation.predict(other, record)
