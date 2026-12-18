"""Check the frozen-word energy and the open preparation separately."""

from dataclasses import replace
from itertools import product

import numpy as np
import pytest

from ...law import prices
from ..law import Repair
from ..order import WEAK, trial_cost
from .contact import QUIET, Report, compare, polar, seed
from .process import certificate, check, cost, settle, start
from .words import BALANCED, MAX_WORD, carrier, energy


@pytest.fixture(scope="module")
def net():
    return carrier(1)


@pytest.mark.parametrize("repair", [Repair(), WEAK, Repair(0.)])
def test_one_home_write_matches_full_normal_ordered_change(net, repair):
    rng = np.random.default_rng(202)
    n = len(net.neighbours)
    for x in range(10):
        q = rng.integers(-3, 4, n)
        w = rng.integers(0, MAX_WORD+1, n)
        before = energy(net, q, w, repair)
        here = Report(int(q[x]), int(w[x]))
        received = [Report(int(q[y]), int(w[y])) for y in net.neighbours[x]]
        result, gain = compare(here, received, net.weight[x], repair)
        q[x], w[x] = result.counter, result.word
        assert gain >= 0
        assert before-energy(net, q, w, repair) == pytest.approx(gain, abs=1e-10)
    for q in (1, 2, 3):
        expected = n*trial_cost(q, len(net.loops)/n, repair.coupling)
        assert cost(net, [polar(1, q)]*n, repair) == pytest.approx(expected)
        assert cost(net, [polar(-1, q)]*n, repair) == pytest.approx(expected)
    # A pure loop has the ordinary price plus the matter response at every incident end.
    q = np.full(n, 2)
    w = np.full(n, MAX_WORD)
    loop = net.loops[0]
    change = energy(net, q, w, repair, loop)-energy(net, q, w, repair)
    assert change == pytest.approx(len(loop)*prices()[1]*(1+192*repair.coupling))


def test_local_induction_all_neighbour_words(net):
    # The first visit is unilateral even at an isolated seed. Other reachable
    # homes are quiet or fully polarized, with nondecreasing counter readings.
    for sign, repair in product((-1, 1), (Repair(), WEAK, Repair(0.))):
        proof = certificate(net, repair)
        best = proof["best_from_neighbour_sum"]
        for component in range(5):
            out, gain = compare(seed(sign, component), [QUIET]*3, net.weight[0], repair)
            assert out == polar(sign, best[0])
            assert gain >= proof["first_write_gain_lower"]
        options = [QUIET, *(polar(sign, r) for r in range(1, 4))]
        for others in product(options, repeat=3):
            total = sum(sign*y.counter for y in others)
            for here in options:
                out, _ = compare(here, others, net.weight[0], repair)
                if here == QUIET and not total:
                    assert out == here
                else:
                    assert out == polar(sign, best[total])


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_sphere_orders(level):
    g = carrier(level)
    n = len(g.neighbours)
    for repair, target in ((Repair(), 3), (WEAK, 2)):
        proof = certificate(g, repair)
        assert proof["writes_per_home_at_most"] == 2 and proof["magnitude"] == target
        initial = start(g, [(0, 1, 0)])
        for reverse in (False, True):
            log = settle(g, initial, repair, reverse)
            assert set(log.final) == {polar(1, target)}
            receipt = check(g, log, repair)
            assert n <= receipt["writes"] <= 2*n
            assert receipt["smallest_gain"] > 0
            assert receipt["unchanged"] >= n


def test_ties_and_counterexamples(net):
    all_quiet = start(net, [])
    assert settle(net, all_quiet).final == all_quiet
    negative = start(net, [(17, -1, 4), (19, -1, 3)])
    assert set(settle(net, negative).final) == {polar(-1, 3)}
    opposed = start(net, [(0, 1, 0), (16, -1, 0)])
    first, other = (settle(net, opposed, reverse=r) for r in (False, True))
    assert first.final != other.final
    for log in (first, other):
        assert len(set(log.final)) > 1
        check(net, log, Repair())
    with pytest.raises(ValueError):
        check(net, replace(first, visits=first.visits[:-1]), Repair())
    forgery = replace(first.visits[0], parents=(-1,)*4)
    with pytest.raises(ValueError):
        check(net, replace(first, visits=(forgery, *first.visits[1:])), Repair())
    with pytest.raises(ValueError):
        seed(0)
    assert QUIET == Report(0, BALANCED)
