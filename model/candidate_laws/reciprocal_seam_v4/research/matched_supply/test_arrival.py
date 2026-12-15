"""Audit the middle-to-end forecast with an independent mode and energy calculation."""

from math import hypot, sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from ..native_pairs import cable, frequency, visit
from . import arrival, catch


def test_counter_and_sensitivity():
    data = arrival.clocks()
    assert data["count"] == 936
    for row in data["rows"]:
        f = row["field"]
        m = 0. if row["paid"] else np.linalg.eigvalsh(cable.target(5, f))[0]
        k = sqrt(2)*RATE
        e = hypot(m, k)
        assert row["price"][0] < e < row["price"][1]
        if row["side"]:
            continue
        c, inputs, _ = arrival.launch(f, row["paid"])
        t = frequency.TIMES
        p = [abs(c.evolve(x, j, t))**2 @ c.book.occupied[:, 2] for j, x in enumerate(inputs)]
        modes = np.linalg.eigh(cable.target(5, f))[1]
        if not row["paid"]:
            assert abs(modes[:, 1] @ visit.prepare(f)[0]) < 1e-9
        overlap = .5 if row["paid"] else modes[0, 0]**2
        expected = .5*overlap*(k/e*np.sin(e*np.array(t)))**2
        assert np.max(abs(p[1]-p[0]-expected)) < 1e-5
    with pytest.raises(ValueError):
        arrival.infer((1., 2.), (1., 2.))


def test_held_out_arrivals_and_work():
    targets = arrival.forecast(arrival.clocks())
    measured = catch.sample(targets)
    for target, row in zip(targets, measured["rows"], strict=True):
        f = row["field"]
        m = np.linalg.eigvalsh(cable.target(5, f))[0]
        assert target["price"][0] < m < target["price"][1]
        first, end = row["checks"]
        assert first["passed"] and end["passed"]
        assert first["work"][1][1] < 0 < first["work"][3][0]
        assert end["price"][0] < m < end["price"][1]
        assert end["tick"] == {0: 308, -1: 232, 1: 237}[f]
        if f == 1:
            assert not target["reached"] and target["best_upper"] < arrival.REQUIRED
            assert end["excess"][2]+measured["error"] < arrival.REQUIRED
        else:
            assert target["reached"] and end["excess"][2]-measured["error"] > arrival.REQUIRED
        for reading in (first, end):
            assert abs(sum(reading["excess"])-1) < 3*measured["error"]
            low, high = np.sum(reading["work"], axis=0)
            assert low < m < high
    for r in catch.controls(targets):
        assert r["unsigned"][2] < .47 and r["paid_b"][2] < .93
