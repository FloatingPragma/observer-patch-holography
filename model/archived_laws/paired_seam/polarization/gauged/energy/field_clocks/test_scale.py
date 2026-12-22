"""Check the new calibration and the effects on the moving matter sector."""

from dataclasses import replace

import numpy as np
import pytest

from .....wilson.geometry import load_sphere
from ....law import Law, hopping
from ...law import prices
from ..law import Repair
from ..order import WEAK
from ..settling.contact import polar
from ..settling.individual.experiment import TICK
from ..settling.individual.triangle import comparison, material
from ..settling.movement.ring.experiment import report
from ..settling.movement.ring.world import world
from ..settling.neutral import work
from ..settling.occupation import E
from ..settling.words import STRENGTH, carrier
from .law import MATCHED, faces
from .weigh import comparison as compare_charged
from .weigh import neutral


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_signed_work_and_charge_conserving_triangle(level):
    net = carrier(level)
    for r, repair in ((3, Repair()), (2, WEAK), (3, Repair(branch="global"))):
        final = (polar(-1, r),)*len(net.neighbours)
        readings = compare_charged(net, final, repair, faces(net)[0])
        predicted = readings["neutral_forecast"]
        assert predicted["pair_per_clock_radian"].high < 1
        m = np.array(STRENGTH)*r
        for j in range(10):
            data = comparison(net, final, repair, TICK, mode=j, verbose=True,
                              field_kernel=MATCHED)
            for x, interval in zip(data["homes"], data["sums"], strict=True):
                remove = work(net, x, m, repair.coupling, E[j], 0*E[j])
                add = work(net, x, m, repair.coupling, 0*E[j], E[j])
                assert interval.low <= TICK*(remove+add) <= interval.high
            held = data["held_path"]
            old = material(replace(held, mutual=None))
            if repair.branch == "electric" and j == 6:
                assert old.low > data["withheld_forecast"].high
            if repair.branch == "global" or j >= 8:
                assert held.mutual.low <= 0 <= held.mutual.high


def test_transverse_reading_by_rotating_occupied_spinors():
    net = carrier(1)
    n = len(net.neighbours)
    repair = Repair()
    final = (polar(1, 3),)*n
    x, observed = neutral(net, final, repair, faces(net)[0])
    t = hopping(load_sphere(1))
    h = Law().matter(t, "weak", np.full(n, 3))
    sites = np.arange(n).repeat(2)
    g = np.eye(n)
    g[np.arange(n)[:, None], net.neighbours] = 1/3
    split = (1+g[sites[:, None], sites])/2

    def mean(up, down):
        b = np.vstack((np.eye(2*n), -np.eye(2*n)))/np.sqrt(2.)
        for spin, z in enumerate((up, down)):
            col = 2*x+spin
            b[:, col] = 0
            b[col+2*n*int(z < 0), col] = 1
        k = b.T @ (h @ b)
        # Three colour and one weak component stay polarized.
        traces = k.diagonal().real.reshape(n, 2).sum(axis=1)-3*36
        square = traces @ g @ traces-(abs(k)**2*split).sum()
        return traces.sum()-repair.coupling*square/2

    for other, name in ((1, "lower"), (-1, "upper")):
        result = TICK*(mean(1, other)-mean(-1, other))
        assert abs(observed[name]-result) < 1e-12


@pytest.mark.parametrize("spread", [False, True])
def test_operator_product_with_motion(spread):
    net = carrier(1)
    n = len(net.neighbours)
    rule = Repair()
    final = (polar(1, 3),)*n
    old = world(net, final, rule, spread=spread)
    new = world(net, final, rule, spread=spread, field_kernel=MATCHED)
    delta = new.generator-old.generator
    # Construct one operator per home from the raw path fluxes. Keep the
    # source-only scalar until after summing all ordered pairs.
    flux = np.zeros_like(net.neighbours, dtype=int)
    for path in new.rim.paths:
        for i, j in zip(path[:-1], path[1:], strict=True):
            flux[i, tuple(net.neighbours[i]).index(j)] += 24 if spread else 3
            flux[j, tuple(net.neighbours[j]).index(i)] -= 24 if spread else 3
    u = np.eye(13)[np.arange(-1, 12)]

    def total(terms):
        return sum(a @ (terms[net.neighbours[x]].sum(axis=0)-2*a)/3
                   for x, a in enumerate(terms))

    fixed = prices()[flux % 13].sum(axis=1)[:, None, None]*np.eye(13)/2
    constant = total(fixed)
    for row in (0, 27, 105, 209):
        terms = fixed.copy()
        for i, x in enumerate(new.rim.ring):
            links = new.electric[row][:, [i-1, i]]
            terms[x] += np.diag(prices()[links].sum(axis=1)/2)-(u+u.T)/10
        truth = -rule.coupling*(total(terms)-constant)/2
        block = slice(row*13, (row+1)*13)
        assert np.max(abs(delta[block, block].toarray()-truth)) < 1e-11
    a, b = delta.nonzero()
    assert np.array_equal(a//13, b//13)


@pytest.mark.parametrize("rule,r", [(Repair(), 3), (WEAK, 2), (Repair(branch="global"), 3)])
def test_level_four_retains_transport_bound(rule, r):
    net = carrier(4)
    final = (polar(1, r),)*len(net.neighbours)
    row = report(net, final, rule, field_kernel=MATCHED)
    assert row["single_vacancy_lower"] > .83
    assert row["from_each_lower"] > (.32 if r == 3 else .08)
    if rule.branch == "electric":
        assert row["single_path_far_upper_from_A"] < .04
