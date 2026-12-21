"""Repeat prescribed offers until accepted, with all detector outcomes retained."""

from copy import deepcopy
from itertools import product
from math import exp

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..radar.release import opening
from . import funded, residue
from .funded import E, close, turn

WORK = [2 / 15, 2 / 15, 11 / 15]
CERTAIN = [0, 0, 0, 0, 1]


def spectators(panel):
    assert panel in funded.PANELS
    return {
        1: E if panel[0] == "1" else turn(1, -1) @ E,
        2: E if panel[1] == "1" else turn(0, -1) @ E,
        18: turn(0, 1) @ E,
        8: turn(1, 1) @ E,
        3: turn(0, 1) @ E,
    }


def start(hand, panel, spare=None):
    close(np.linalg.norm(hand), 1)
    close(hand[:3], 0)
    loads = np.ones(20, int)
    loads[0], loads[13] = 2, 0
    sim = opening(funded.prices(spare, opening=True), loads)
    sim.hands[0], sim.hands[13] = hand, funded.VACANCY
    for h, ray in spectators(panel).items():
        sim.hands[h] = ray
    return sim


def offers(sim, panel):
    """List fixed contacts and bits including the terminal comparison."""
    assert panel in funded.PANELS
    word = []
    for a, bit in enumerate(panel):
        if bit == "1":
            word.append(event(sim, (a, a + 1), 1))
        word.append(event(sim, (a, a + 1), 0))
    word.extend(
        [
            event(sim, (13, 18), 1),
            event(sim, (8, 18), 0),
            event(sim, (3, 8), 0),
            event(sim, (2, 3), funded.BIT),
        ]
    )
    return tuple(word)


def run(hand, panel, spare, rng):
    """A supplied protocol. Only a wait causes a retry. Stop at the meeting."""
    sim = start(hand, panel, spare)
    records = []
    for op in offers(sim, panel):
        while True:
            row, answers = sim.compare(op, rng)
            records.append((row, answers))
            if row["outcome"] != "waiting":
                assert row["outcome"] in ("odd", "strict")
                break
    assert records[-1][0]["outcome"] == "strict"
    return sim, records


def waits(sim, op):
    """Replay a failure of each kind in succession at this step."""
    before = sim.hands.copy()
    a, b = sim.actors(op)
    ready = np.exp(law.BETA * (law.GAMMA - sim.reserve2[[a, b]] / 2))
    for mask in ((0, 1), (1, 0), (1, 1)):
        row, answers = sim.compare(op, Branch(mask))
        assert row["outcome"] == "waiting" and row["before"] == row["after"]
        close([r["probabilities"][0] for r in answers], ready)
        close(abs(np.sum(sim.hands * before.conj(), axis=1)), 1)
    return float(ready.prod())


def accepted(sim, op, n):
    """Enumerate the complete conditional work law and every phase probability."""
    states = []
    probabilities = []
    for work in product(range(3), repeat=n):
        trial = deepcopy(sim)
        row, answers = trial.compare(op, Branch((0, 0, *work)))
        assert row["outcome"] == ("strict" if n == 2 else "odd")
        assert len(answers) == 2 + 2 * n
        for reply in answers[2 : 2 + n]:
            close(reply["probabilities"], WORK)
        if n:
            first = answers[2 + n]
            close(first["probabilities"], CERTAIN)
            assert first["answer"] == 4
        if n == 2:
            assert first["home"] == 2 and answers[-1]["home"] == 3
            probabilities.append(answers[-1]["probabilities"])
        else:
            close(trial.hands[:, :3], 0)
            if states:
                # All work outcomes give the same rays before the next step.
                close(abs(np.sum(trial.hands * states[0].hands.conj(), axis=1)), 1)
        states.append(trial)
    return states[0], np.array(probabilities)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reference = funded.verify()["tag4"]
    minimum = 1.0
    checks = trials = 0
    worst = 0.0
    table = {name: [] for name in funded.HANDS}
    for name, hand in funded.HANDS.items():
        for i, panel in enumerate(funded.PANELS):
            q = reference[name][i]
            expected = [(1 - q) / 2, 0, 0, (1 - q) / 2, q]
            for spare in funded.SPARES:
                sim = start(hand, panel, spare)
                for op in offers(sim, panel):
                    next_load = sim.load_branch(op.index, op.choice)[:2]
                    n = sum(
                        sim.load[h] != 1 and x == 1
                        for h, x in zip(sim.actors(op), next_load, strict=True)
                    )
                    minimum = min(minimum, waits(sim, op))
                    sim, tags = accepted(sim, op, n)
                    checks += 1
                assert np.all(sim.load == 1)
                assert np.array_equal(sim.reserve2, funded.prices(spare))
                route = [0, 1, 2, 3, 8, 18, 13]
                assert np.array_equal(
                    sim.electric, -residue.current(sim.mesh.pair.tolist(), route)
                )
                assert np.flatnonzero(
                    abs(sim.cycles.T @ sim.electric) > 2
                ).tolist() == [0, 7]
                close(abs(np.delete(sim.hands[:, 4], 3)), 1)
                assert tags.shape == (9, 5)
                worst = max(worst, float(np.max(abs(tags - expected))))
                trials += 1
                if spare is None:
                    table[name].append(float(tags[0, 4]))
    assert trials == 96 and checks == 672 and worst < 2e-12
    close(minimum, exp(law.BETA * (2 * law.GAMMA - 8)))
    # Leave the first single uncalibrated on 00. Its tag 4 is no longer certain.
    sim = start(E, "00")
    sim.hands[1] = E
    _, answers = sim.compare(offers(sim, "00")[0], Branch((0, 0, 2)))
    control = answers[-1]["probabilities"][4]
    assert 0 < control < 0.999 and answers[-1]["home"] == 0
    return dict(
        panels=list(funded.PANELS),
        trials=trials,
        checks=checks,
        waits_tested=3 * checks,
        minimum_ready_pair=minimum,
        max_error=worst,
        tag4=table,
        uncalibrated_tag4=control,
        spectator_inputs={
            p: {
                h: [[z.real, z.imag] for z in ray[3:]]
                for h, ray in spectators(p).items()
            }
            for p in funded.PANELS
        },
    )


if __name__ == "__main__":
    results = collect()
    print(results["trials"], results["checks"], results["max_error"])
