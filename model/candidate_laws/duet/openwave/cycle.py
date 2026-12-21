"""Clock started by transfer. Resolve all ages at the next local encounter."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import cos, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
BASIS = np.eye(5, dtype=complex)
AGES = (1, 2, 5, 10, 25, 50, 75, 100, 101, 151, 201)


def opening(graph, sign):
    loads = np.ones(20, int)
    loads[[0, 13]] = [1 + sign, 1 - sign]
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] += 1
    sim.hands[:] = BASIS[4]
    sim.hands[0] = BASIS[0]
    sim.energy2 = sim.total()
    return sim


def binary(sim, ray, home=6):
    trial = deepcopy(sim)
    trial.hands[home] = ray
    op = event(trial, (0, 6), 0, "reserve")
    _, reports = trial.compare(op, Branch((0, 0)))
    return reports[int(home == 6)]["probabilities"][0]


def launch(graph, sign):
    sim = opening(graph, sign)
    op = event(sim, (0, 6), int(sign < 0))
    setting = law.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {0, 6}))
    branches, _ = pair_branches(sim, op)
    input_ray = np.kron(*sim.hands[[0, 6]])
    tagged = sum(
        float(np.linalg.norm(k @ input_ray) ** 2)
        for key, k in branches.items()
        if len(key) == 4 and key[:2] == (0, 0) and key[-1] == 4
    )
    weight = 0.0
    for work in range(3):
        trial = deepcopy(sim)
        key = (0, 0, work, 4)
        row, reports = trial.compare(op, Branch(key))
        weight += float(np.prod([r["probabilities"][j] for r, j in zip(reports, key, strict=True)]))
        assert row["outcome"] == "odd" and row["after"]["load"] == [1, 1 + sign]
        assert reports[-1]["home"] == 0 and reports[-1]["answer"] == 4
        assert abs(trial.hands[0, 4]) > 1 - 1e-12 and np.all(trial.reserve2 == 6)
        turn = law.pulse(row["port"], row["angle"])
        assert abs(np.vdot(turn[:, 0], trial.hands[6])) > 1 - 1e-12
    assert abs(weight - tagged) < 1e-12
    return trial, op, setting * weight, turn


def isolate(sim, op):
    """Exhaust the all-ready ledger outcomes and locate every signed turn."""
    counts = {}
    for kind, total, settings in (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2)):
        for address, bit in product(range(total), range(settings)):
            offer = law.Opportunity(kind, address, bit)
            trial = deepcopy(sim)
            row = trial.apply(offer)
            k = row["outcome"]
            counts[k] = counts.get(k, 0) + 1
            if kind == "load" and address == op.index:
                assert k == "odd"
                assert (row["after"] == row["before"]) == (bit == op.choice)
            else:
                assert row["after"] == row["before"]
                if kind == "load" and 6 in trial.actors(offer):
                    assert k == "insufficient_reserve"
                if kind == "load" and 0 in trial.actors(offer):
                    assert k == "quiet"
                    u = law.pulse(trial.mesh.port[address], (2 * bit - 1) * pi / 6)
                    np.testing.assert_allclose(u @ law.DOUBLET, law.DOUBLET @ u, rtol=0, atol=1e-13)
    assert counts["odd"] == 2 and sum(counts.values()) == 180
    return counts


def density(ray):
    return np.outer(ray, ray.conj())


def word_check(sim, op, word):
    """One native taped branch. On each prefix question the helper waits."""
    sim = deepcopy(sim)
    for symbol in word:
        edge = event(sim, (6, 16), 0)
        row, _ = sim.compare(edge, Branch((int(symbol == "W"), 1)))
        assert row["outcome"] == "waiting"
    row, _ = sim.compare(op, Branch((0, 0)))
    assert row["outcome"] == "odd" and row["before"] == row["after"]
    return binary(sim, sim.hands[6])


def panel(graph, sign, angle):
    sim, op, launch_probability, turn = launch(graph, sign)
    ledger = isolate(sim, op)
    per_question = Fraction(str(law.OFFER_WEIGHTS[0])) / 30 / touch(sim, {6})
    assert per_question == Fraction(26, 165)
    p0, p1 = [binary(sim, ray) for ray in BASIS[:2]]
    d = binary(sim, BASIS[4], 0)
    hazard = float(per_question) * d
    a = (p1 - binary(sim, sim.hands[6])) / (p1 - p0)
    eta = sqrt(p0 * p1) / (1 - sqrt((1 - p0) * (1 - p1)))
    assert 0 < a < 1 and 0 < eta < 1
    # Sum zero or more waits before the next tick in the score basis.
    rates, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(6))
    step = np.outer(ready, ready.conj()) / (1 - np.outer(wait, wait.conj()))
    np.testing.assert_allclose(np.diag(step), 1, rtol=0, atol=1e-13)
    assert abs(step[1, 0] - eta * np.exp(-1j * angle)) < 1e-13
    trial = deepcopy(sim)
    row, _ = trial.compare(op, Branch((0, 0)))
    inverse = law.pulse(row["port"], row["angle"]).conj().T
    np.testing.assert_allclose(inverse @ turn, BASIS, rtol=0, atol=1e-13)
    rho = density(sim.hands[6])
    erased = rho.copy()
    erased[0, 1:] = 0
    erased[1:, 0] = 0

    def read(state):
        return float(np.real(rates @ np.diag(inverse @ state @ inverse.conj().T)))

    for word in ("", "R", "W", "WR", "RW", "RRR", "W" * 4 + "R" * 7):
        vector = ready ** (1 + word.count("R")) * wait ** word.count("W") * sim.hands[6]
        assert abs(word_check(sim, op, word) - read(density(vector / np.linalg.norm(vector)))) < 1e-12

    samples = []
    baseline = p1 + (p0 - p1) * (a * a + (1 - a) ** 2)
    for n in range(1, max(AGES) + 1):
        rho *= step
        erased *= step
        actual = read(rho)
        control = read(erased)
        amplitude = 2 * a * (1 - a) * (p0 - p1) * eta**n
        predicted = baseline + amplitude * cos(n * angle)
        assert abs(control - baseline) < 1e-12 and abs(predicted - actual) < 1e-12
        if n in AGES:
            mass = launch_probability * (1 - hazard) ** (n - 1) * hazard / 2
            samples.append(
                dict(
                    ticks=n,
                    per_opening=mass,
                    ready=actual,
                    erased=control,
                    predicted=predicted,
                    cosine=(actual - control) / amplitude,
                    contrast_per_opening=mass * (actual - control),
                )
            )
    return dict(
        sign=sign,
        ledger=ledger,
        launch_probability=launch_probability,
        hold_probability=launch_probability / 2,
        tick_hazard=hazard,
        per_tick_visibility=eta,
        ground_weight=a,
        sharp_ready=[p0, p1, d],
        checked_ages=max(AGES),
        samples=samples,
    )


def stationary(graph, sign, mobile):
    """A quiet hand at the receiver can make the same conditional clock."""
    sim = law.ExponentialRepair(np.ones(20, int), *graph)
    sim.hands[:] = BASIS[4]
    sim.hands[6] = BASIS[0]
    sim.reserve2[:] = 6
    sim.energy2 = sim.total()
    bit = int(sign < 0)
    row, answers = sim.compare(event(sim, (0, 6), 1 - bit), Branch((0, 0)))
    assert row["outcome"] == "quiet" and row["before"] == row["after"]
    tag = law.OFFER_WEIGHTS[0] / 60 / float(touch(sim, {0, 6}))
    tag *= answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
    # All other hands stay in D. The first successful load turn touching 6
    # may now be on any of three contacts, with two settings apiece.
    hazard = 3 * mobile["tick_hazard"]
    original = density(sim.hands[6])
    rates, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(6))
    step = np.outer(ready, ready.conj()) / (1 - np.outer(wait, wait.conj()))
    row, _ = sim.compare(event(sim, (0, 6), bit), Branch((0, 0)))
    assert row["outcome"] == "quiet" and row["before"] == row["after"]
    inverse = law.pulse(row["port"], row["angle"]).conj().T
    table = []
    for sample in mobile["samples"]:
        n = sample["ticks"]
        read = float(np.real(rates @ np.diag(inverse @ (original * step**n) @ inverse.conj().T)))
        assert abs(read - sample["ready"]) < 1e-12
        table.append(dict(ticks=n, ready=read, per_opening=tag * (1 - hazard) ** (n - 1) * hazard / 6))
    return dict(launch_probability=tag, tick_hazard=hazard, samples=table)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    from . import pair_energy

    angle = pair_energy.verify()["predicted_angle"]
    graph = law.graph()
    cases = [panel(graph, sign, angle) for sign in (1, -1)]
    for left, right in zip(*[c["samples"] for c in cases], strict=True):
        assert abs(left["ready"] - right["ready"]) < 1e-12
    quiet = [stationary(graph, c["sign"], c) for c in cases]
    return dict(predicted_angle=angle, panels=cases, quiet=quiet)


def verify():
    calculated = collect()
    if not same(calculated, json.loads(RECEIPT.read_text())):
        raise ValueError("Cycle comparison changed")
    return calculated


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
