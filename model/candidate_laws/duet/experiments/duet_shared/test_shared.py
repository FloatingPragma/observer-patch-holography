"""Tests of Duet Shared and the separate Duet control."""

from copy import deepcopy
from itertools import product
from math import exp, isclose
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as duet

from . import bounds, candidate, flight, phase, read, replay


@pytest.mark.parametrize("size", [2, 5])
def test_local_gate_and_uniform_change(size):
    for spare in product((0, 2, 9), repeat=size):
        baseline = dict(candidate.masks(spare))
        shifted = dict(candidate.masks([v + 7 for v in spare]))
        assert isclose(sum(baseline.values()), 1)
        for i, n in enumerate(spare):
            assert isclose(
                sum(w for mask, w in baseline.items() if mask[i]), exp(-n / 32)
            )
        for mask in baseline.keys() | shifted.keys():
            expected = baseline.get(mask, 0) * exp(-7 / 32)
            if not any(mask):
                expected += 1 - exp(-7 / 32)
            assert isclose(shifted.get(mask, 0), expected, abs_tol=1e-14)
        assert isclose(baseline[(True,) * size], exp(-max(spare) / 32))


@pytest.mark.parametrize("sign", [-1, 1])
def test_both_clocks_and_all_receivers(sign):
    graph = flight.layout()
    lower, upper = bounds.source_bounds()
    assert 0.88903 < upper < 0.88904 < 0.89273 < lower < 0.89274
    for name, law in flight.LAWS.items():
        low = bounds.toward(law, graph, sign, 1)
        high = bounds.toward(law, graph, sign, 6)
        assert lower <= low and high <= upper
        assert isclose(high / low, exp(-2 / 32))
        assert isclose(
            low, read.UPPER**2 * exp(-(1 if law is candidate.SharedRepair else 2) / 32)
        )
        for k in (0, 1, 7):
            assert bounds.trip(law, graph, sign, k) == (1, k + 1)


def test_same_ready_chance_different_coincidences():
    # Compare both events on incoming mixed hands and uneven reserves.
    graph = flight.layout()
    for pair in [(0, 0), (0, 3), (3, 3), (3, 5)]:
        sim = candidate.SharedRepair(np.ones(20, int), *graph)
        sim.reserve2[[0, 6]] = np.array(pair) + 6
        sim.energy2 = sim.total()
        op = phase.event(sim, (0, 6), 0)
        expected = np.array(
            [
                abs(sim.hands[h]) ** 2
                @ np.exp((duet.SCORES - sim.reserve2[h] / 2) / 16)
                for h in (0, 6)
            ]
        )
        rows = np.zeros(2)
        joint = 0.0
        cdf = 0.0
        for mask, mass in candidate.masks(pair):
            trial = deepcopy(sim)
            branch = phase.Selected([int(not a) for a in mask], cdf + mass / 2)
            _, observed = trial.compare(op, branch)
            cdf += mass
            rates = np.array([tag["probabilities"][0] for tag in observed])
            rows += mass * rates
            joint += mass * rates.prod()
            assert tuple(tag["admitted"] for tag in observed) == mask
            for i, h in enumerate((0, 6)):
                if not mask[i]:
                    np.testing.assert_allclose(trial.hands[h], sim.hands[h], atol=1e-13)
        np.testing.assert_allclose(rows, expected, rtol=0, atol=2e-14)
        assert isclose(joint, expected.prod() * exp(min(pair) / 32))


def test_replay_and_mask_conflicts():
    sim = bounds.opening(candidate.SharedRepair, flight.layout(), -1)
    op = phase.event(sim, (0, 6), 1)
    row, replies = deepcopy(sim).compare(op, phase.Selected((0, 1), 0.94))
    assert [r["admitted"] for r in replies] == [True, False]
    same, answers = deepcopy(sim).compare(op, recorded_choices=replies)
    assert same == row and [r["answer"] for r in answers] == ["ready", "wait"]
    bad = deepcopy(replies)
    bad[1]["answer"] = "ready"
    with pytest.raises(ValueError, match="readiness"):
        sim.compare(op, recorded_choices=bad)
    bad[0]["admitted"], bad[1]["admitted"] = False, True
    with pytest.raises(ValueError, match="admissions"):
        sim.compare(op, recorded_choices=bad)


def test_motion_fringe_from_independent_clock():
    for sign in (-1, 1):
        ref, baseline = phase.panel(flight.layout(), sign, 0)
        for n in (1, 12):
            clock, held = phase.panel(flight.layout(), sign, n)
            a = clock / ref
            np.testing.assert_allclose(
                held, phase.forecast(baseline, a), rtol=0, atol=2e-13
            )
            # The argument alone does not behave as a deterministic frequency.
            assert (
                abs(np.angle(phase.pole(held)) / np.angle(phase.pole(baseline)) - a)
                > 7e-5
            )
            assert abs(phase.pole(held) - (1 - a + a * phase.pole(baseline))) < 2e-7


@pytest.mark.parametrize("name", flight.LAWS)
def test_independent_execution_and_page_order(name):
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root / name).mkdir()
        run = flight.release((root, (name, "neighbour", -1, "mixed", 23428)))
        assert replay.check_run((root, run)) == run["contacts"]
        rows = replay.history(root, run)
        trace = read.trace(read.pages(rows))
        assert trace["questions"] >= 12 and trace["moves"] <= 12
        pos = next(
            i
            for i in range(len(rows) - 1)
            if set(rows[i][0]).isdisjoint(rows[i + 1][0])
        )
        rows[pos], rows[pos + 1] = rows[pos + 1], rows[pos]
        assert read.trace(read.pages(rows)) == trace
        for row in rows:
            row[3] = row[4] = None
        assert read.trace(read.pages(rows)) == trace
        with pytest.raises(ValueError, match="digest"):
            replay.history(root, {**run, "sha256": "0" * 64})
