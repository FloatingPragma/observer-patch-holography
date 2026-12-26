"""Check the first passage, the exact cancellation and the quantum channel test."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...janus import network
from .. import return_rule, sign_channel
from ..exact import Q
from . import handedness, law, trial


def data():
    return json.loads(Path(__file__).with_name("counts.json").read_text(encoding="utf-8"))


def test_replay():
    assert trial.collect() == data()


def test_static_orientation_cuts():
    assert handedness.obstruction(0) == (30, 6)
    assert handedness.obstruction(1) == (120, 12)


def test_planned_scores():
    row = data()
    g = 1/sqrt(5)
    d = (3-2*g)/5
    targets = (g, g, .4+g, -g, d, d, (1+sqrt(5))/4, (1+3*g)/3, 1)
    intervals = {}
    for key, target in zip(trial.SCORES, targets, strict=True):
        negative, positive = row["scores"][key]
        n = negative+positive
        if key.startswith("open"):
            assert n == 10240
        mean = (positive-negative)/n
        radius = sqrt(2*log(360)/n)
        assert abs(mean-target) < radius
        intervals[key] = mean-radius, mean+radius
    assert intervals["minus_low"][0] > max(-.4-g, intervals["minus_high"][1])
    assert intervals["face"][0] > (1+2*g)/3
    assert row["scores"]["cancel"][0] == 0


@pytest.mark.parametrize("level", [0, 1])
def test_orders_and_audit(level):
    seed = 41
    books = law.settle(level, seed)
    trial.inspect(level, seed, books)
    assert books == law.settle(level, seed, 1) == law.settle(level, seed, 2)
    with pytest.raises(ValueError):
        trial.inspect(level, seed+1, books)


def test_reflection_and_anchors():
    turns = []
    for p in network.ports:
        v = trial.reflect(law.direction(p))
        turns.append(next(q for q in network.ports if law.direction(q) == v))
    assert tuple(network.opp[p] for p in turns) in {tuple(r) for r in network.frames.turns}
    assert [turns[i] for i in (0, 1, 5, 7)] == [1, 0, 5, 7]
    assert law.M == return_rule.M
    assert law.step(law.direction(0), 1, True) == law.direction(5)
    assert law.step(law.direction(0), -1, True) == law.direction(network.opp[7])
    assert law.step(law.direction(1), -1, True)[3] == Q(2)/5+law.G
    assert law.step(law.direction(1), -1, False)[3] == -law.G


@pytest.mark.parametrize("forward", [True, False])
def test_exact_maps_and_two_signs(forward):
    m = law.M
    assert law.transport(m, forward) == m
    for p in network.ports:
        v = law.direction(p)
        for i in (-1, 1):
            w = law.step(v, i, forward)
            assert w == trial.update(v, i, forward)
            assert law.inner(w, w) == 1
            assert law.step(w, -i, not forward) == v
            for j in (-1, 1):
                u = law.step(w, j, not forward)
                expected = return_rule.update(return_rule.update(v, i), j)
                assert u == expected
                assert (1+i*law.inner(v, m))*(1+j*law.inner(w, m)) == (
                    1+(i+j)*law.inner(v, m)+i*j*law.D)


def test_every_reachable_count_and_private_cost():
    # A continuation can have at most 11 earlier answers at this size.
    for p, forward, count in product(network.ports, (True, False), range(-11, 12)):
        v = law.responses(p, forward, count)
        assert law.inner(v, v) == 1
        for sign in (-1, 1):
            target = law.responses(p, forward, count+sign)
            assert law.step(v, sign, forward ^ bool(count % 2)) == target
        for sharp in (True, False):
            record = law.Record(p, forward, count, sharp)
            for q in (network.ports if sharp else [0]):
                table = law.decision(record, (q, 1 if sharp else -1))
                masses = sign_channel.counts(len(table)-1)
                prob = sum(x*y for x, y in zip(table, masses, strict=True))
                assert 2*prob-1 == law.inner(v, law.direction(q) if sharp else law.M)


def test_changing_only_the_orientation_is_necessary_for_complete_positivity():
    # Use Cartesian coordinates reconstructed from the six native contrasts.
    def real(v):
        return np.array([float(x.a)+sqrt(5)*float(x.b) for x in v])

    gram = np.array([real(law.direction(p)) for p in return_rule.PORTS])
    basis = np.linalg.eigh(gram)[1][:, -3:]*sqrt(2)
    m = basis.T @ real(law.M)/2
    d = m @ m
    pauli = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])

    for forward in (None, True, False):
        columns = return_rule.T if forward is None else [
            law.transport(law.direction(p), forward) for p in return_rule.PORTS]
        linear = basis.T @ np.array([real(v) for v in columns]).T @ basis/4
        parity = -1 if forward is None else 1
        assert np.linalg.det(linear) == pytest.approx(parity*(1-d))
        for sign in (-1, 1):
            branch = np.block([[np.ones((1, 1)), sign*m[None, :]],
                               [sign*m[:, None], linear]])/2
            choi = sum(branch[i, j]*np.kron(pauli[j].T, pauli[i])/2
                       for i, j in product(range(4), repeat=2))
            if forward is None:
                expected = [-sqrt(1-d)/2, (1-sqrt(d))/2, sqrt(1-d)/2, (1+sqrt(d))/2]
            else:
                expected = [0, 0, 0, 1]
            np.testing.assert_allclose(np.linalg.eigvalsh(choi), expected, atol=1e-12)
