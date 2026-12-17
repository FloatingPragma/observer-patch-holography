"""Check the first signed readout on the nine right receivers and the missing phase."""

import json

import numpy as np
import pytest

from .. import after
from . import leading as b
from . import sampling, transfer


def stored():
    return json.loads((transfer.HERE / "leading.json").read_bytes())


def test_launches():
    assert sampling.reproduce("leading", b.report) == stored()
    assert b.geometry() == [4, 4]+[3]*28


@pytest.mark.parametrize("o", (0, 1))
def test_first_receipt(o):
    times = b.cone()
    assert times[-1] == 16
    for j, label in enumerate(b.SIGNS):
        probabilities = b.collider(o, label)
        independent = b.sector(o, label)
        for step, row in enumerate(probabilities):
            got = independent.distribution(step)
            v = np.array([sum(p for w, p in got.items() if w[site] == label)
                          for site in map(independent.owners.index, b.route.PATH[8:])])
            np.testing.assert_allclose(row, v, rtol=0, atol=2e-12)
        eta = b.efficiency(o)[j]
        assert .00194 < eta**9 < .00196
        for k, stop in enumerate(times):
            assert max(probabilities[:stop, k+1]) == 0
            assert abs(probabilities[stop, k+1]-eta**(k+1)) < 1e-12
            assert b.collider(o, label, (stop, k))[16, 9] == 0
    for label in (2, 3):
        np.testing.assert_allclose(b.collider(o, label), b.collider(o, 1), atol=1e-12, rtol=0)


def test_announced_departures():
    # Simultaneous two-sided Hoeffding allowance for all the short records.
    h = np.sqrt(np.log(2*1024/.01)/(2*b.N))+1e-9
    for o, data in enumerate(stored()["runs"]):
        cal = np.array(data["calibration"])/b.N
        assert np.max(abs(cal[0]-b.efficiency(o))) < h
        for j in range(1, 10):
            # Propagate the uncertainty of the first receiver into its jth power.
            error = j*(.5+h)**(j-1)*h
            estimate = cal[0]**j
            assert abs(cal[j-1]-estimate).max() < h+error
            for sample in data["cases"]:
                p = np.asarray(sample["departure"])/b.N
                observed = np.asarray(sample["stations"][j-1])/b.N
                assert abs(observed.sum(axis=1)-1).max() < 1e-12
                predicted = b.rates(p, estimate)
                budget = h+error+h*(.5+h)**j
                assert abs(observed[:, :2]-predicted).max() < budget
                assert abs(observed[:, :2]-predicted[:, ::-1]).max() > budget
        for example in data["cases"]:
            values = np.asarray(example["end"]).reshape(2, after.LENGTH, 3)
            assert np.all(values.sum(axis=2) == b.N)
            for curve in values:
                scaled = curve[:, 0]/b.N/cal[0, 0]**9
                freq, amp, err = after.frequency(scaled*after.CURVE_N)
                assert abs(freq-(.797618072, .867260101)[o]) < .00013
                assert amp > (.006, .14)[o] and err < .0035
