"""Independent checks for load records, ordered transfer and the home 10 return."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import log, pi

import numpy as np
import pytest

from . import candidate, charge_modes as cm
from .round_screen import receive
from .round_screen.spectra.identification import charge_orbit as co


def test_copies_and_comparator():
    info, tape, receipts = receive.both(1801)
    assert [r["receiver"] for r in receipts.values()] == [0, 19]
    assert receipts["first"]["active_sha256"] == (
        "2406381d9cabc6df1cd8b1131fbb31bd33b1739de03bf15c469f95c3de0eabeb")
    flux = receive.loads(info, tape)
    rows = cm.tally(info, tape)
    assert rows["all"] == [49, 19]
    assert rows["unique"] == [6, 2]
    assert rows["previous_decrease"] == [20, 7]
    assert rows["opening_increase"] == [15, 7]
    # Each strict repair also gives one unit of flux.
    assert np.count_nonzero(flux) == rows["all"][1]+info["strict_repairs"]
    with pytest.raises(ValueError, match="native"):
        cm.tally(info, dict(tape, hi=tape["lo"], lo=tape["hi"]))
    with pytest.raises(ValueError, match="native"):
        cm.tally(info, dict(tape, hi=tape["lo"]))
    with pytest.raises(ValueError, match="preparation"):
        cm.tally(dict(info, initial_loads=[1]*20), tape)


def test_ratio_inversion():
    assert cm.interval(0, 0) == [0., 1.]
    for n, k in [(10, 0), (10, 10), (782258, 391294), (12527, 6307)]:
        lo, hi = cm.interval(n, k)
        assert lo <= .5 <= hi
        for p in (lo, hi):
            if 0 < p < 1:
                assert -k*log(2*p)-(n-k)*log(2*(1-p)) == pytest.approx(log(1000))
    with pytest.raises(ValueError):
        cm.interval(2, 3)


def direct_gates(info):
    """Use literal loads in ballot order. No wire permutation or layer code."""
    states = np.ones((3420, 20), dtype=np.int8)
    for row, (a, b, c) in enumerate(co.states()):
        states[row, a] = 2
        states[row, [b, c]] = 0
    lookup = {tuple(v):i for i, v in enumerate(states)}
    assert len(lookup) == 3420
    _, order, *_ = candidate.appointments(info)
    gates = []
    for i, j in order:
        move = states.copy()
        move[:, [i, j]] = move[:, [j, i]]
        diff = abs(states[:, i]-states[:, j])
        ix = np.array([lookup[tuple(v)] for v in move])
        gates.append((ix, diff == 1, diff == 2))
    return states, gates


def test_all_trajectories_and_return_weights():
    info = receive.both(1801)[0]
    result = co.compare(info)
    states, gates = direct_gates(info)
    source = next(i for i, s in enumerate(co.states()) if s == (10, 8, 18))
    step = np.arange(len(states))
    dead = np.zeros(len(states), bool)
    swaps = np.zeros(len(states), int)
    for ix, odd, loss in gates:
        dead |= loss[step]
        swaps += odd[step]
        step = ix[step]
    periods, lengths = Counter(), []
    for i in range(len(states)):
        j, k = i, 1
        while not dead[j] and step[j] != i:
            j, k = step[j], k+1
            assert k <= 20
        if dead[j]:
            lengths.append(k)
        else:
            periods[k] += 1
    assert result["cycles"] == {str(d):v//d for d, v in periods.items()} == {"8":3, "12":1}
    assert result["longest"] == max(lengths) == 15
    assert result["transient"] == len(lengths) == 3384
    i = source
    for triple, cost in zip(result["path"], result["swaps"], strict=True):
        assert not dead[i] and cost == swaps[i]
        assert list(np.flatnonzero(states[i] == 2)) == triple[:1]
        assert list(np.flatnonzero(states[i] == 0)) == triple[1:]
        i = step[i]
    assert i == source and len(result["path"]) == 8
    assert len(set(a for a, _, _ in result["path"])) == 8
    assert sum(result["swaps"]) == 64
    for p in (.5, 1-2**-16):
        law = np.zeros(len(states))
        law[source] = 1
        for expected in result["native_returns"]:
            for _ in range(8):
                for ix, odd, loss in gates:
                    law[odd] = (1-p)*law[odd]+p*law[ix[odd]]
                    law[loss] = 0
            law[states[:, 10] != 2] = 0
            if p == .5:
                assert law.sum() == pytest.approx(expected, rel=1.e-12, abs=0)
        if p > .5:
            assert law.sum() >= result["alternative_lower"] > .99
    assert 3.13e-25 < result["native_returns"][-1] < 3.14e-25


def test_resolvent_budget():
    radius = Fraction(1, 64)
    error = Fraction(2*3*8, 65536)
    assert 15*(1-radius)**-15 < 20
    assert 1/radius+7/Fraction(7, 10) < 80
    assert 12/Fraction(24, 100) < 80
    assert 2*np.sin(pi/24)-float(radius) > .24
    assert 2*np.sin(pi/8)-float(radius) > .7
    assert radius*80**2*error/(1-80*error) < Fraction(1, 8)
    assert (1-radius)**42 > Fraction(1, 2)
    assert 42*(pi/4-np.arcsin(float(radius))) > 10*pi


def test_killed_products():
    # A trivalent graph with all orderings, rotated to start with (0,1).
    # Twelve ordered positions for one vacancy and one double.
    loc = np.array(list(permutations(range(4), 2)))
    lookup = {tuple(v):j for j, v in enumerate(loc)}
    eyes = np.eye(len(loc))
    edges = [(i, j) for i in range(4) for j in range(i+1, 4)]
    for vacancy, double in ((.47, .47), (.5, .5), (.53, .53), (.47, .53), (.53, .47)):
        gates = []
        for i, j in edges:
            swap = np.arange(4)
            swap[[i,j]] = j,i
            ix = [lookup[tuple(v)] for v in swap[loc]]
            has_vacancy = (loc[:, 0] == i) | (loc[:, 0] == j)
            p = np.where(has_vacancy, vacancy, double)[:, None]
            matrix = (1-p)*eyes+p*eyes[ix]
            matrix[np.any(loc == i, axis=1) & np.any(loc == j, axis=1)] = 0
            gates.append(matrix)
        for suffix in permutations(gates[1:]):
            k = gates[0]
            for g in suffix:
                k = g @ k
            z = np.linalg.eigvals(k)
            bound = 2 if vacancy == double == .5 else 109/47
            assert np.all(abs(z)*abs(1-z) <= bound*(1-abs(z)**2)+1.e-12)
            if vacancy == double == .5:
                assert np.linalg.norm(np.linalg.matrix_power(k, 10)@(eyes-k), 2) <= .4


@pytest.mark.parametrize("n,k", [(342416, 171489), (439842, 219805), (6337, 3179), (6190, 3128)])
def test_separate_transfer_ranges(n, k):
    lo, hi = cm.interval(n, k)
    assert .47 < lo < .5 < hi < .53
    ratio = Fraction(53, 47)
    bound = 2*ratio+(ratio-1)/2
    assert bound == Fraction(109, 47)
    assert bound/(1+bound) < Fraction(7, 10)
    assert 27*Fraction(4, 5)**2 > (3*bound/2)**2
