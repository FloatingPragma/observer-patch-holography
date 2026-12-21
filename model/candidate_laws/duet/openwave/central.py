"""Compare two four-tick records which restore the same prices and pay different link phases."""

from fractions import Fraction as F
import json
from math import acos, exp, prod
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import current
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
INPUTS = [w for w in current.words(4) if 1 not in w]
OUTPUTS = current.words(2)
Q = exp((d.GAMMA - 3.5) / 16)
P = exp((d.GAMMA - 3) / 16)
HIGH = exp((d.GAMMA - 4) / 16)


def source_panel():
    turns, source, ready, _ = current.frame()
    vectors = []
    for word in INPUTS:
        u = source
        for port in word:
            u = turns[port, -1] @ ready @ u
        vectors.append(u)
    current.certify_span([current.coordinates(u) for u in vectors])
    return current.as_complex(np.array(vectors)).T


def opening(graph):
    sim = current.opening(graph)
    sim.hands[1] = np.eye(5)[4]
    return sim


def block(sim, active):
    return [
        event(sim, (0, 1), k, "load" if active else "reserve")
        for k in ((0, 1, 1, 0) if active else (0, 1, 0, 1))
    ]


def record(graph, x, y, bit, active, insert=None, count=1):
    """Check native joint rates, summing both work meters on each round trip."""
    sim = opening(graph)
    chance = 1.0
    ops = []

    def ask(op, mask, expected):
        nonlocal chance
        row, answers = sim.compare(op, Branch(mask))
        assert row["outcome"] == expected
        chance *= prod(r["probabilities"][i] for r, i in zip(answers[:2], mask[:2], strict=True))
        ops.append(op)
        return row, answers

    def hold(port):
        row, _ = ask(event(sim, (0, current.PEER[port]), 0), (0, 0), "odd")
        assert row["before"] == row["after"]

    for port in x:
        hold(port)
    initial = sim.reserve2.copy()
    for _ in range(count):
        for op in block(sim, active):
            row, answers = ask(op, (0, 0), "odd" if active else "transferred")
            if len(answers) > 2:
                assert answers[-1]["home"] in (0, 1) and answers[-1]["answer"] == 4
                assert abs(answers[-1]["probabilities"][4] - 1) < 1e-12
        assert np.array_equal(sim.load, sim.initial) and np.array_equal(sim.reserve2, initial)
        assert not sim.electric.any() and abs(sim.hands[1, 4]) > 1 - 1e-12
    if insert is None:
        ask(event(sim, (0, 1), 0), (0, 1), "waiting")
    else:
        hold(insert)
    for port in y + (1,):
        hold(port)
    ask(event(sim, (1, 2), 1), (0, 0), "odd")
    _, answers = ask(event(sim, (0, 1), bit), (0, 0, 1, 1), "strict")
    assert answers[3]["home"] == answers[-1]["home"] == 1
    chance *= answers[3]["probabilities"][1]
    mass = F(1)
    pending = set()
    for op in reversed(ops):
        pending.update(sim.actors(op))
        mass *= (F(13, 1200) if op.kind == "load" else F(1, 600)) / touch(sim, pending)
    return float(mass), chance * np.array(answers[-1]["probabilities"])


def peer(x, y, active, insert, count):
    other = Q**2 * (P if active else HIGH) ** 2
    return Q ** (len(x) + len(y) + 3) * P * (1 - Q if insert is None else Q) * other**count


def branch_matrix(graph, active):
    """Factor the actual two-home instrument on the prepared spectator."""
    sim = opening(graph)
    embed = np.kron(np.eye(5), np.eye(5)[:, 4:5])
    action = embed
    weight = 1.0
    for op in block(sim, active):
        branches, _ = pair_branches(sim, op)
        i = int(sim.load[0] != 1)
        weight *= sim.readiness_amplitudes(sim.store_levels(i))[0][4]
        if (0, 0) in branches:
            action = branches[0, 0] @ action
        else:
            for key, k in branches.items():
                if len(key) == 4 and key[-1] != 4:
                    assert np.linalg.norm(k @ action) < 1e-12
            # Work 3 has weight 11/15 for e4, and every work
            # label gives the same conditional phase and outgoing ray.
            action = branches[0, 0, 2, 4] @ action
            weight *= 11 / 15
        sim.apply(op)
    k = embed.T @ action
    np.testing.assert_allclose(embed @ k, action, atol=1e-12, rtol=0)
    return k / np.sqrt(weight)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = d.graph()
    sources = source_panel()
    _, tests, steps = current.panel()
    m = steps[None]
    at_floor = m * np.exp((0.5 - 1j) * 0.5 / 16)
    common = m @ m @ at_floor @ at_floor
    arms = {active: branch_matrix(graph, active) for active in (False, True)}
    for k in arms.values():
        np.testing.assert_allclose(k.conj().T @ k, common.conj().T @ common, atol=1e-12, rtol=0)
    # Commutes because score 0 is the axis of port 1 and the other triplet scores agree.
    turn = steps[1] @ np.linalg.inv(m)
    np.testing.assert_allclose(turn @ m, m @ turn, rtol=0, atol=1e-12)
    tables = {}
    witnesses = []
    options = [(False, None), (True, None)] + [(False, p) for p in current.PEER]
    for active, insert in options:
        matrix = steps[insert] @ arms[active]
        joint = abs(tests @ matrix @ sources) ** 2 * current.PHASE_WEIGHT[:, None]
        tables["link" if active else insert] = joint.reshape(-1, len(INPUTS))
        for x, y in [((), ()), ((0, 5, 0, 5), (1, 0))]:
            for bit in (0, 1):
                weight, actual = record(graph, x, y, bit, active, insert)
                row = OUTPUTS.index(y) * 2 + bit
                predicted = peer(x, y, active, insert, 1) * joint[row, :, INPUTS.index(x)]
                np.testing.assert_allclose(actual, predicted, rtol=0, atol=1e-12)
                witnesses.append(weight * sum(actual))
    u, sv, vh = np.linalg.svd(tables[None], full_matrices=False)
    assert sv[24] > 1e-8 and sv[25] < 1e-12
    maps = {k: (u[:, :25].T @ a @ vh[:25].T) / sv[:25] for k, a in tables.items()}
    step = maps["link"]
    # Nine triplet and four doublet coordinates are fixed; six complex entries rotate.
    theta = acos((np.trace(step) - 13) / 12)
    assert abs(theta - 5 / 18) < 1e-8
    for port in current.PEER:
        assert np.max(abs(step @ maps[port] - maps[port] @ step)) < 1e-7
    spectrum = np.sort(np.angle(np.linalg.eigvals(step)))
    np.testing.assert_allclose(spectrum, [-theta] * 6 + [0.0] * 13 + [theta] * 6, atol=1e-8, rtol=0)

    repeated = []
    for count in (1, 2, 4):
        for active in (False, True):
            weight, actual = record(graph, (), (), 0, active, None, count)
            arm = np.diag(np.exp(1j * theta * np.diag(d.DOUBLET))) if active else np.eye(5)
            vector = m @ np.linalg.matrix_power(arm @ common, count) @ sources[:, 0]
            predicted = (
                abs(tests[0] @ vector) ** 2 * current.PHASE_WEIGHT * peer((), (), active, None, count)
            )
            np.testing.assert_allclose(actual, predicted, atol=1e-13, rtol=0)
            repeated.append(
                dict(
                    blocks=count,
                    moving=active,
                    joint_match=float(weight * sum(actual)),
                    phase=(actual / sum(actual)).tolist(),
                )
            )
    return dict(
        inputs=len(INPUTS),
        effects=len(tables[None]),
        span=25,
        nonzero_modes=12,
        inferred_angle=round(theta, 8),
        checks=len(witnesses),
        smallest_match=float(min(witnesses)),
        largest_match=float(max(witnesses)),
        four_tick_amplitudes=np.abs(np.diag(common)).tolist(),
        repeated=repeated,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Central comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
