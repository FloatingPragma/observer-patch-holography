"""Audit every short supply, the native field rule and the two frozen comparisons."""

import numpy as np
import pytest

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ..native_pairs import cable
from ..open_guide import return_clock
from . import audit, forecast, machine, rail, receivers


def test_source_and_rail():
    r = machine.strict()
    assert sum(x["chance"] for x in r if x["accepted"]) == .5
    assert {x["position"] for x in r if x["accepted"]} == {1}
    for size in range(1, 5):
        for offset in range(-3, 2):
            s = rail.supply(size, offset)
            p = rail.certify(size, offset)
            assert all(x+y == p["total"] for x, y in zip(p["levels"], p["prices"], strict=True))
            for state in s.states:
                div = np.zeros(len(state.stocks), dtype=int)
                for (i, j), f in zip(s.edges, state.fields, strict=True):
                    div[i] += f
                    div[j] -= f
                assert tuple(div) == tuple(CHARGE_THIRDS[x] for x in state.stocks)
    assert rail.supply(1).move(0, -1, 2) is None
    with pytest.raises(ValueError):
        rail.supply(1, 2)


@pytest.mark.parametrize("f", forecast.FIELDS)
def test_complete_generators(f):
    for n, k in ((2, 1), (3, 1), (4, 1), (2, 2)):
        r = audit.transfer(n, f, k)
        assert r["residual"] < 1e-10
        assert r["holders"] == 5*sum(r["lengths"])
        if n == 4:
            assert (r["words"], r["injections"], r["moves"]) == (6435, 1716, 32604)
            assert r["holders"] == 135 and r["offset"] == 4302
    # The same first tip gives ordinary service if its outward bridge is disabled.
    m = machine.Machine(2, 1, f, unplug=1)
    y = receivers.Run(m, 0).rates((1, 2))
    for t, p in enumerate(y, start=1):
        assert abs(p[1]-abs(cable.arm(5, f).evolve(t)[1])**2) < 1e-10
    controls = audit.controls(f)
    assert controls["absent"]["difference"] > .7
    assert controls["unsigned"]["difference"] > .25
    assert controls["just_b"]["difference"] > .19
    assert controls["complete"]["difference"] > .4


def test_registered_visit_plan():
    expected = forecast.plan()
    data = receivers.sample(expected)
    assert sum(x["agreed"] for x in data["rows"]) == expected["count"] == 6400
    assert max(x["residual"] for x in data["rows"]) < 2e-5
    for observed, target in zip(data["clocks"], expected["clocks"], strict=True):
        assert (observed["field"], observed["mask"]) == (target["field"], target["mask"])
        a, b = target["price"]
        lo, hi = observed["price"]
        assert lo <= b and hi >= a
        if observed["mask"] & 1:
            assert lo < 0 < hi and hi-lo < 5e-8
        else:
            assert lo > .01
    x, y = [receivers.Run(machine.Machine(3, k, 0), 0) for k in (0, 1)]
    copied = receivers.storage(x, y, copy_rail=True)
    assert np.max(np.ptp(copied, axis=1)) == 0
    with pytest.raises(ValueError, match="return"):
        return_clock.line(np.rint(1e6*copied), 1e6, .001)
