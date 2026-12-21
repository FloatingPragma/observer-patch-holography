"""Read a clock on six paths from phase outcomes of opposite load signs."""

from copy import deepcopy
from functools import cache
from itertools import pairwise
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from ...receipts import same
from ..five_receivers import measure
from ..impulse.audit import finish
from ..impulse.word import factor

OUT = Path(__file__).with_suffix(".json")
SINK = {1: 5, 4: 7, 6: 15}
PEER = {1: 2, 4: 3, 6: 16}
SPOKES = ((0, 1), (0, 4), (0, 6))
BENDS = ((1, 0, 4), (4, 0, 6), (6, 0, 1))


def prepare(start, sign):
    load = np.ones(20, int)
    load[list(SINK.values())] -= sign
    load[start] += sign
    sim = law.ExponentialRepair(load, *measure.GRAPH)
    sim.reserve2[:] = measure.Q2
    sim.energy2 = sim.total()
    sim.hands[:] = measure.E[4]
    sim.check()
    return sim


def offers(sim, path, sign, extra, word):
    """List only successive local questions. A departure leaves a fresh upper ray."""
    for a, b in pairwise(path):
        op = event(sim, sorted((a, b)), int((a > b) == (sign > 0)))
        yield a, b, op, (0, 0, 2, 4)
    a = path[-1]
    terminal = event(sim, (a, SINK[a]), int(sign < 0))
    for answer in extra:
        assert answer in "RW"
        yield a, SINK[a], terminal, (int(answer == "W"), 1)
    for label in word:
        b = 0 if label == "-" else PEER[a]
        op = event(sim, sorted((a, b)), int((a > b) != (sign > 0)))
        yield a, b, op, (0, 0)
    yield a, SINK[a], terminal, (0, 0)


@cache
def effects(home, sign, halves):
    """Strict contact on a blank link, summing all outputs except the external phase."""
    sim = prepare(home, sign)
    sim.reserve2[home] = halves
    sim.energy2 = sim.total()
    sink = SINK[home]
    op = event(sim, (home, sink), int(sign < 0))
    ops, bill = pair_branches(sim, op)
    assert bill["outcome"] == "strict"
    out = np.zeros((5, 5, 5), complex)
    for key, action in ops.items():
        if key[:2] == (0, 0):
            branch = action @ measure.inject(home, sink)
            out[key[-1]] += branch.conj().T @ branch
    return out


def probabilities(path, sign, extra, word):
    """Pull the five final effects back through the accepted and refused questions."""
    sim = prepare(path[0], sign)
    contacts = list(offers(sim, path, sign, extra, word))
    weight = float(factor(sim, [op for _, _, op, _ in contacts]))
    actions, bills = [], []
    for a, b, op, answers in contacts[:-1]:
        assert sim.load[a] == 1 + sign
        ops, bill = pair_branches(sim, op)
        action = (ops[answers] @ measure.inject(a, b)).reshape(5, 5, 5)
        move = len(answers) == 4
        # Place the outgoing spectator axis first. A hold only needs an upper
        # spectator. On a move the retained phase tag resets it to ray four.
        if (a < b) != move:
            action = action.transpose(1, 0, 2)
        assert np.linalg.norm(action[: 4 if move else 3]) < 1e-13
        actions.append(action)
        if 1 not in answers[:2]:
            before = sim.reserve2.sum()
            assert sim.apply(op) == bill and bill["outcome"] == "odd"
            if move:
                bills.append(int(before - sim.reserve2.sum()) // 2)
                assert sim.load[b] == 1 + sign
    j, sink, last, _ = contacts[-1]
    if path[0] == path[-1]:
        assert not sim.electric.any() and np.all(sim.reserve2 == measure.Q2)
    assert sim.electric[last.index] == 0 and sim.reserve2[sink] == measure.Q2
    out = effects(j, sign, int(sim.reserve2[j]))
    assert sim.apply(last)["outcome"] == "strict"
    assert set(sim.load - 1) == {0, -sign}
    for action in reversed(actions):
        out = sum(k.conj().T @ out @ k for k in action)
    x = measure.INPUTS
    prob = ((out @ x) * x.conj()).sum(axis=1).real
    assert prob.min() >= -1e-14 and prob.sum(axis=0).max() <= 1
    return prob, weight, bills


def replay(path, sign, extra, word, index, predicted):
    """Check one input and analysis against the sequential comparison, then settle."""
    sim = prepare(path[0], sign)
    sim.hands[path[0]] = measure.INPUTS[:, index]
    *before, last = offers(sim, path, sign, extra, word)
    mass = 1.0
    for _, _, op, key in before:
        _, answers = sim.compare(op, Branch(key))
        for item, k in zip(answers, key, strict=True):
            mass *= item["probabilities"][k]
    _, sink, op, _ = last
    dist = np.zeros(5)
    for work in range(3):
        trial = deepcopy(sim)
        bill, answers = trial.compare(op, Branch((0, 0, 2, work)))
        assert bill["outcome"] == "strict" and answers[-1]["home"] == sink
        # The opposite sign was pure upper. The departing upper hand's
        # detector results sum to one independently of the sink's results.
        p = mass * answers[0]["probabilities"][0] * answers[1]["probabilities"][0]
        dist += (
            p
            * answers[3]["probabilities"][work]
            * np.array(answers[-1]["probabilities"])
        )
    np.testing.assert_allclose(dist, predicted, atol=1e-17, rtol=1e-10)
    finish(trial, -sign)


def table(path, sign, extra):
    samples = []
    for k, word in enumerate(measure.WORDS):
        prob, weight, bills = probabilities(path, sign, extra, word)
        if k == 5:
            index = 4 * (len(path) % 6) + int(sign < 0)
            replay(path, sign, extra, word, index, prob[:, index])
        samples.append(prob * weight)
    joint = np.array(samples)
    z = measure.unit(measure.complex_rows(joint))
    hits = joint.sum(axis=1)
    assert hits.min() > 0
    return dict(
        angle=measure.angle(z),
        least=float(np.linalg.svd(z, compute_uv=False)[-1]),
        free_hit=[float(hits.min()), float(hits.max())],
        bills=bills,
        # One pair of raw joint probabilities for a directly repeatable setting.
        phase_0_3=joint[0, [0, 3], 0].tolist(),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    edges = set(map(tuple, measure.GRAPH[0].pair.tolist()))
    assert all(path in edges for path in SPOKES)
    assert all(tuple(sorted((a, b))) not in edges for a, _, b in BENDS)
    signs = (1, -1)
    local = {j: [table((j,), s, "") for s in signs] for j in SINK}

    def observe(path, extra):
        readings = [table(path, s, extra) for s in signs]
        angles = [
            measure.wrap(a["angle"] - b["angle"])
            for a, b in zip(readings, local[path[-1]], strict=True)
        ]
        assert readings[0]["bills"] == readings[1]["bills"]
        return dict(
            path=list(path),
            extra=extra,
            signs=readings,
            changes=angles,
            paired=measure.wrap(sum(angles)),
        )

    # Calibrate by a refused comparison at 1, without a single move.
    calibration = observe((1,), "R")
    step = calibration["paired"]
    assert abs(step - 2 * law.BETA * (6 * law.GAMMA - 4)) < 2e-11
    paths = (
        SPOKES
        + BENDS
        + tuple((a, 0, a) for _, a in SPOKES)
        + tuple((a, 0, b, 0, a) for a, _, b in BENDS)
    )
    rows = [observe(path, "") for path in paths]
    for path in ((0, 1), (1, 0, 4, 0, 1)):
        rows.extend(observe(path, extra) for extra in ("R", "W"))
    grid = [measure.wrap(step * n) for n in range(6)]
    separation = min(
        abs(measure.wrap(a - b)) for j, a in enumerate(grid) for b in grid[j + 1 :]
    )
    for row in rows:
        errors = [abs(measure.wrap(row["paired"] - x)) for x in grid]
        decoded = int(np.argmin(errors))
        row["decoded"] = decoded
        assert min(errors) < 2e-11
        assert decoded == len(row["path"]) - 1 + row["extra"].count("R")
        assert all(s["least"] > 0.008 for s in row["signs"])
    assert all(s["least"] > 0.008 for pair in local.values() for s in pair)
    assert all(row["decoded"] == 1 for row in rows[:3])
    assert all(row["decoded"] == 2 for row in rows[3:9])
    assert all(row["decoded"] == 4 for row in rows[9:12])
    # Half of each retraced count predicts the complete six-distance table.
    half = [row["decoded"] / 2 for row in rows[6:12]]
    assert half == [r["decoded"] for r in rows[:6]]
    ratio = sqrt(sum(x * x for x in half[3:]) / (3 * sum(x * x for x in half[:3])))
    assert ratio > 1
    return dict(
        sign_order=list(signs),
        launch_reference="first input (e0+e3)/sqrt(2), no analyser holds",
        local={str(j): v for j, v in local.items()},
        calibration=calibration,
        angle_grid=grid,
        nearest_tolerance=separation / 2,
        routes=rows,
        measured_proportions=half,
        euclidean_min_relative_error=(ratio - 1) / (ratio + 1),
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Star comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
