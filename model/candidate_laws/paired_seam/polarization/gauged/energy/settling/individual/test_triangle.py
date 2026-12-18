"""Check the charge-preserving scale against independent endpoint readings."""

from dataclasses import replace

import numpy as np
import pytest

from ...law import Repair
from ...order import WEAK
from ..contact import polar
from ..neutral import work
from ..occupation import E
from ..words import STRENGTH, carrier
from .experiment import TICK
from .triangle import comparison, infer, measures, sides


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_every_component(level):
    net = carrier(level)
    for rule, r in ((Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)):
        final = (polar(1, r),)*len(net.neighbours)
        m = np.array(STRENGTH)*r
        for j in range(10):
            results = comparison(net, final, rule, TICK, mode=j)
            a, b, c = results["homes"]

            def single(x, remove):
                out, into = (E[j], 0*E[j]) if remove else (0*E[j], E[j])
                return TICK*work(net, x, m, rule.coupling, out, into)

            for x, interval in zip((a, b, c), results["sums"], strict=True):
                assert interval.low <= single(x, True)+single(x, False) <= interval.high
            hidden = single(a, True)+single(c, False)
            for interval in (results["withheld_forecast"], results["withheld"]):
                assert interval.low <= hidden <= interval.high


def test_unequal_sums_and_bad_controls():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    records = {}
    loss = np.array([-.05, .01, .04])
    gain = np.array([.01, .03, -.03])
    for i, path in enumerate(sides(net)):
        j = (i+1) % 3
        for x, y, route in ((i, j, path), (j, i, path[::-1])):
            if (x, y) != (0, 2):
                records[x, y] = measures(net, final, Repair(), route, TICK)
    base = infer(records)
    varied = {}
    for (x, y), row in records.items():
        charge = loss[x]+gain[y]
        varied[x, y] = replace(row, pair=type(row.pair)(row.pair.low+charge,
                                                        row.pair.high+charge))
    trial = infer(varied)
    delta = [v.low-w.low for v, w in zip(trial["sums"], base["sums"], strict=True)]
    assert np.allclose(delta, loss+gain)
    change = trial["withheld_forecast"].low-base["withheld_forecast"].low
    assert abs(change-loss[0]-gain[2]) < 1e-12
    a = varied[0, 1]
    varied[0, 1] = replace(a, links=(999, *a.links[1:]))
    with pytest.raises(ValueError):
        infer(varied)
    varied[0, 1] = replace(a, ordinary=(a.ordinary[0], a.ordinary[1].scale(1.05)))
    with pytest.raises(ValueError):
        infer(varied)
