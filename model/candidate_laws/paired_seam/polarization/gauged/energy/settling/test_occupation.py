"""Test the two kinds of clock against complete occupied projections."""

from dataclasses import replace

import numpy as np
import pytest

from ......reciprocal_seam_v6.geometry import load_sphere
from ....law import Law, hopping
from ...law import charges
from ..law import Repair
from ..order import WEAK
from .bank import receivers
from .contact import polar
from .neutral import batches, comparison, emit
from .occupation import CHARGE, E, MOVES, Occupations
from .source import controls
from .words import carrier


def test_common_protocol_and_different_domains():
    assert np.array_equal(CHARGE, np.repeat(charges("electric"), 2))
    assert not (MOVES @ CHARGE).any()
    assert np.linalg.matrix_rank(MOVES) == 9
    assert sum(len(a) for a, _ in batches("electric")) == 116896
    assert sum(len(a) for a, _ in batches("global")) == 2**20
    # In the continuous null direction, a nonzero change in a colour
    # by one would need a change of three in the charged weak slots.
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    a = comparison(net, final, Repair(), exhaustive=True)
    b = comparison(net, final, Repair(branch="global"))
    assert a["checked"] == 116896 and a["examples"] == b["examples"]
    assert a["parity_phases"][0] == a["parity_phases"][1]
    assert a["transfer_phases"][0] != a["transfer_phases"][1]
    hole, extra = a["examples"]
    assert hole["work"].high < extra["work"].low
    assert not comparison(net, final, Repair(0.))["resolved"]


def test_nearest_signs_and_error_budget():
    net = carrier(2)
    final = (polar(-1, 2),)*len(net.neighbours)
    cal = controls(net, final, WEAK)
    reader = Occupations(cal, envelope=True)
    assert reader.margin > 1e-8 and reader.parity.radius < .1
    # Adversarial error signs on the weakest number comparison.
    def bias(row, seed):
        index = np.arange(row.size).reshape(row.shape)
        return row+cal.standard.error*np.where((index+seed) % 3, 1, -1)

    std = replace(cal.standard, base=bias(cal.standard.base, 0), single=bias(cal.standard.single, 1))
    biased = Occupations(replace(cal, standard=std))
    lost, new = next(batches("electric"))
    phases, base, extra, _ = emit(net, final, WEAK, lost, new)
    one, two = biased.decode(bias(phases, 1), bias(base, 0)-bias(extra, 2))
    assert np.array_equal(one, lost) and np.array_equal(two, new)
    with pytest.raises(ValueError):
        reader.decode(phases, base-extra+.001)
    with pytest.raises(ValueError):
        Occupations(replace(cal, standard=replace(std, error=1e-5)))
    with pytest.raises(ValueError):
        Occupations(controls(net, final, Repair(0.)))


def projected_cost(net, repair):
    """Build the whole native occupied matrix for each of the five components."""
    n = len(net.neighbours)
    t = hopping(load_sphere(1))
    local = np.arange(n).repeat(2)
    g = np.eye(n)
    g[np.arange(n)[:, None], net.neighbours] = 1/3
    # Columns in the X basis, with opposite parities on the two halves.
    a = np.eye(2*n)
    basis = np.block([[a, a], [-a, a]])/np.sqrt(2.)
    labels = np.tile(local, 2)
    weight = (1+g[labels[:, None], labels])/2
    matrices = []
    for block in ("colour", "weak"):
        b = Law().matter(t, block, np.full(n, 3))
        projected = basis.T @ (b @ basis)
        matrices.append((projected.diagonal().real, abs(projected)**2*weight))

    def cost(words):
        trace = np.zeros(n)
        contraction = 0.
        for j in range(5):
            diag, square = matrices[int(j >= 3)]
            bits = words[:, 2*j:2*j+2, :].transpose(2, 0, 1).ravel()
            trace += (diag*bits).reshape(2, n, 2).sum(axis=(0, 2))
            contraction += bits @ square @ bits
        return trace.sum()-repair.coupling/2*(trace @ g @ trace-contraction)

    return cost


def test_reversals_vacancies_and_doubles_against_full_sphere():
    net = carrier(1)
    n = len(net.neighbours)
    final = (polar(1, 3),)*n
    a, homes = receivers(net)
    ticks = (.011, .0095, .0125)
    rule = Repair()
    reader = Occupations(controls(net, final, rule))
    cost = projected_cost(net, rule)
    original = np.zeros((n, 10, 2))
    original[:, :, 0] = 1
    initial = cost(original)
    lost, new = next(batches("electric", size=2**20))
    for k in (379, 19558, 51617, 107584):
        phases, base, extra, expected = emit(net, final, rule, lost[k], new[k], ticks)
        ordinary, other = reader.decode(phases, base-extra)
        estimate = reader.weigh(ordinary, other)
        words = original.copy()
        words[a, :, 0] -= lost[k]
        words[a, :, 1] += new[k]
        start = cost(words)
        assert abs(expected-ticks[0]*(start-initial)) < 1e-12
        assert estimate.low <= expected <= estimate.high
        for u, x in enumerate(homes):
            for j in (0, 7, 9):
                trial = words.copy()
                trial[x, j] = [0, 1]
                assert abs(phases[10*u+j]-ticks[u]*(cost(trial)-start)) < 1e-12
        for move, actual in zip(MOVES, extra, strict=True):
            trial = words.copy()
            trial[0, :, 0] += np.minimum(move, 0)
            trial[0, :, 1] += np.maximum(move, 0)
            assert abs(actual-ticks[0]*(cost(trial)-start)) < 1e-12


def test_global_assignment_without_neutrality():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    rule = Repair(branch="global")
    reader = Occupations(controls(net, final, rule))
    lost = E[6]
    added = np.zeros_like(lost)
    phases, base, extra, truth = emit(net, final, rule, lost, added)
    one, two = reader.decode(phases, base-extra)
    assert (two-one) @ CHARGE == -3
    band = reader.weigh(one, two)
    assert band.low <= truth <= band.high
