"""Try to break the separate one-charge readings on the joined guide."""

from math import hypot, sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from ..native_pairs import cable
from ..open_guide import lane
from . import closed_plan, complement, fork, forecast, kinetic_plan, local_recoil, local_work
from . import reversal
from .closed import Closed


def test_reversal_and_independent_local_work():
    training = closed_plan.sample()
    assert training["gain"][0] < RATE < training["gain"][1]
    expected = closed_plan.predict(training)
    received = reversal.sample(expected)
    altered = reversal.sample(expected, shift=1/108, seed=1117)
    work = local_work.sample()
    for trial, fields in enumerate(closed_plan.SETTINGS):
        row = received["rows"][trial]
        assert row["passed"] == 20 and row["matched"]
        observed = work["rows"][trial]
        assert .24 < observed["preparation"]["accepted"] < .27
        total = 0.
        for leg, name in enumerate(("left", "right")):
            reading = training["rows"][trial][name]
            m = np.linalg.eigvalsh(cable.target(5, fields[leg]))[0]
            total += m
            assert reading["rest"][0] < m < reading["rest"][1]
            for bank in observed["checks"]:
                if bank["side"] == leg:
                    a, b = bank["price"]
                    assert a < m < b and b-a < .005
                    if fields[0] != fields[1]:
                        assert 2*b < row["price"][0] or 2*a > row["price"][1]
        assert row["price"][0] < total < row["price"][1]
        extra = altered["rows"][trial]
        assert not extra["matched"] and extra["passed"] < 5
        assert extra["price"][0] < total+1/108 < extra["price"][1]


@pytest.mark.parametrize("f", local_recoil.FIELDS)
def test_individual_recoil(f):
    scale = kinetic_plan.weak_rate(forecast.plan()["calibration"])
    data = local_recoil.sample(scale["impulse"])
    p = local_recoil.rates(f)
    # The neutral calibration provides the impulse. Neither beam uses the pair energy.
    k = sqrt(2)*RATE*abs(kinetic_plan.phase().real)
    m = np.linalg.eigvalsh(cable.target(5, f))[0]
    for row in data["rows"]:
        if row["field"] == f:
            a, b = row["price"]
            assert a < m < b and b-a < 2e-5
            l, h = row["increment"]
            assert l < hypot(m, k)-m < h
    assert np.max(abs(p-local_recoil.rates(f, shift=1/108))) < 1e-8
    assert np.max(abs(p-local_recoil.rates(f, graded=False))) > .24
    # Compare the long waits with a direct calculation on the two modes.
    t = np.array(local_recoil.TIMES)
    u, v = np.linalg.eigh(cable.target(5, f))
    e = np.hypot(u, k)
    phases = np.exp(-1j*np.outer(t, u))+np.cos(np.outer(t, e))-1j*u/e*np.sin(np.outer(t, e))
    signal = abs(phases @ ((lane.probe(f).conj() @ v)*v[0])/2)**2
    assert np.max(abs(p[1]-p[0]-signal)) < 1e-5
    with pytest.raises(ValueError):
        local_recoil.infer(np.zeros(len(t)), .01, scale["impulse"])


def test_complement_and_charge_record():
    for fields in closed_plan.SETTINGS:
        check = complement.audit(*fields)
        assert [x["words"] for x in check["rows"]] == [225, 400, 225]
        assert max(x["residual"] for x in check["rows"]) < 1e-10
    c = Closed(0, -1)
    for k in (0, 1, 2):
        part = c.book.left == k
        assert np.all(c.spine[c.cut[0]].fields[part] == -3*k)
        assert np.all(c.book.occupied[part, 6:].sum(axis=1) == 4-k)
    for hands in closed_plan.HANDS:
        x, y = c.inputs(hands)
        c.fork(x, hands, inverse=True)
        c.fork(y, hands, inverse=True)
        assert abs(x[c.book.labels[c.book.blank]]-1) < 1e-10
        assert abs(y[c.book.labels[c.book.blank]]) < 1e-10
        assert abs(y[c.book.labels[c.book.blank-64+16]]-1) < 1e-10
    mark = reversal.rates(c, closed_plan.STOPS, copy=True)
    assert np.max(abs(reversal.signed(mark))) == 0


def test_common_source_fork():
    assert len(fork.check_ports()) == 6
    r = complement.sample()
    assert max(map(abs, r["contrasts"])) < r["error"] < .003
    assert min(r["altered"]) > .21
    for f in (0, -1):
        m = fork.transfer(f)
        assert m["residual"] < 1e-10 and abs(m["turn"]+1) < 1e-10
        assert np.ptp(m["contrast"]) > .016
        assert np.ptp(m["copy"]) < 1e-10
