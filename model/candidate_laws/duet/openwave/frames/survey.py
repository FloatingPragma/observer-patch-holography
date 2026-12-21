"""Recover a signed carrier's three local axes and compare them across transfers."""

from itertools import pairwise
import json
from math import log10, prod
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
GRAPH = law.graph()
FACE = (0, 1, 2, 3, 4, 0)
SUPPORT = (
    (13, 12, 11, 16, 6),
    (13, 14, 19, 5),
    (13, 18, 9),
    (13, 18, 8),
    (13, 12, 17, 7),
)
CONTACTS = {
    i: sorted(int(pair.sum() - i) for pair in GRAPH[0].pair if i in pair)
    for i in FACE[:-1]
}


def opening(start, sign):
    load = np.ones(20, dtype=int)
    load[start] += sign
    load[13] -= sign
    sim = law.ExponentialRepair(load, *GRAPH)
    sim.reserve2.fill(17)
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def asks(path, sign, column, row, extra=None, compensate=False, skip=None, rest=0):
    """The ready holder always counts a tick, including at the skipped turn."""
    i, j = path[0], path[-1]
    if column is not None:
        for _ in range(2):
            yield i, column, sign, "hold"
    for _ in range(rest):
        yield i, CONTACTS[i][0], sign, "skip"
    if extra is not None:
        yield i, extra, sign, "hold"
    for k, (a, b) in enumerate(pairwise(path)):
        if compensate:
            yield a, b, sign, "skip" if k == skip else "hold"
        yield a, b, sign, "move"
    if row is not None:
        for _ in range(3):
            yield j, row, sign, "hold"
    for a, b in pairwise(SUPPORT[j]):
        yield a, b, -sign, "move"
    yield j, SUPPORT[j][-1], sign, "cancel"


def traverse(sim, questions):
    """Execute a selected list up to the terminal question."""
    ticks = [0] * 20
    word = 0.0
    cost = []
    for a, b, s, action in questions:
        assert sim.load[a] == 1 + s
        assert sim.load[b] == (1 - s if action == "cancel" else 1)
        move = int((a > b) == (s > 0))
        bit = move if action in ("move", "cancel") else 1 - move
        op = event(sim, sorted((a, b)), bit)
        if action == "cancel":
            assert a < b
            return op, word, ticks, cost
        key = [0, 0]
        if action == "skip":
            key[int(b > a)] = 1
        elif action == "move":
            key.extend([2, 4])
        before = int(sim.reserve2.sum())
        branch = Branch(key)
        receipt, answers = sim.compare(op, branch)
        ticks[a] += 1
        ticks[b] += int(action != "skip")
        word += log10(
            law.OFFER_WEIGHTS[0]
            / 60
            * prod(
                ans["probabilities"][k]
                for k, ans in zip(key, answers[: len(key)], strict=True)
            )
        )
        cost.append((before - int(sim.reserve2.sum())) / 2)
        if action == "skip":
            assert receipt["outcome"] == "waiting"
        else:
            assert receipt["outcome"] == "odd"
            assert sim.load[a] == (1 if action == "move" else 1 + s)
    raise ValueError("Missing cancellation")


def settle(sim):
    # One compatible continuation to stable faces. Any branch after the
    # terminal read has the same classical ledger in this experiment.
    releases = []
    while True:
        active = np.flatnonzero(abs(sim.cycles.T @ sim.electric) >= 3)
        if not len(active):
            break
        face = int(active[0])
        op = law.Opportunity("face", face, 0)
        record, _ = sim.compare(op, Branch([0] * 5))
        assert record["outcome"] == "released"
        releases.append(face)
    sim.check()
    return releases


def read(path, sign, column, row, **settings):
    sim = opening(path[0], sign)
    op, word, ticks, cost = traverse(sim, asks(path, sign, column, row, **settings))
    a, b = sim.actors(op)
    before = int(sim.reserve2.sum())
    receipt, answers = sim.compare(op, Branch([0, 0]))
    assert receipt["outcome"] == "strict" and np.all(sim.load == 1)
    ticks[a] += 1
    ticks[b] += 1
    word += log10(law.OFFER_WEIGHTS[0] / 60 * prod(x["probabilities"][0] for x in answers[:2]))
    cost.append((before - int(sim.reserve2.sum())) / 2)
    # In D both work filters are scalar, and the strict sign is common.
    # The marginal of the second phase meter is branch independent.
    assert len(answers) == 6
    assert answers[-1]["home"] == b and answers[-1]["analyser"] == "native"
    p = answers[-1]["probabilities"][4]
    releases = settle(sim)
    return float(p), float(word), ticks, cost, releases


def table(path, sign, **settings):
    rates, weights, ticks, bills = [], [], [], []
    for row in CONTACTS[path[-1]]:
        data = []
        for col in CONTACTS[path[0]]:
            p, logweight, counts, costs, releases = read(
                path, sign, col, row, **settings
            )
            assert 0 <= p <= 1
            data.append(p)
            weights.append(logweight)
            ticks.append(counts)
            bills.append((costs, releases))
        rates.append(data)
    assert all(b == bills[0] for b in bills)
    return dict(
        probabilities=rates,
        log10_prefix_range=[min(weights), max(weights)],
        active_ticks=[int(i) for i in np.flatnonzero(np.sum(ticks, axis=0))],
        first_ticks=ticks[0],
        bills=bills[0][0],
        releases=bills[0][1],
    )


def contrast(row):
    return 2 * np.array(row["probabilities"]) - 1


def generator(rotation):
    # Only invariant traces in the three independent readout coordinates.
    c = (np.trace(rotation) - 1) / 2
    assert abs(np.linalg.det(rotation) - 1) < 1e-10 and 0 < c < 1
    return (rotation - np.linalg.inv(rotation)) / (2 * np.sqrt(1 - c * c)), float(c)


def cosine(a, b):
    return float(-np.trace(a @ b) / 2)


def infer(archive):
    """No axes, port matrices, charges, or spectrum supplied to the inverse."""
    bases = {i: contrast(archive[f"base_{i}"]) for i in FACE[:-1]}
    inv = {i: np.linalg.inv(b) for i, b in bases.items()}
    holds, axes, angles, dots, links, residuals = {}, {}, [], [], [], []
    for i in FACE[:-1]:
        for j in CONTACTS[i]:
            rot = contrast(archive[f"hold_{i}_{j}"]) @ inv[i]
            holds[i, j] = rot
            axes[i, j], c = generator(rot)
            angles.append(c)
        for a, b in pairwise(CONTACTS[i] + CONTACTS[i][:1]):
            dots.append(cosine(axes[i, a], axes[i, b]))
    transport = np.eye(3)
    for i, j in pairwise(FACE):
        step = contrast(archive[f"move_{i}_{j}"]) @ inv[i]
        sent = step @ axes[i, j] @ np.linalg.inv(step)
        links.append(cosine(sent, axes[j, i]))
        residuals.append(float(np.linalg.norm(sent - axes[j, i])))
        transport = step @ holds[i, j] @ transport
    loop = contrast(archive["compensated"]) @ inv[0]
    control = contrast(archive["skipped"]) @ inv[0]
    uncorrected = contrast(archive["bare"]) @ inv[0]
    delta = (contrast(archive["skipped"]) - contrast(archive["compensated"])) / 2
    r, c = np.unravel_index(abs(delta).argmax(), delta.shape)
    np.testing.assert_allclose(transport, loop, atol=1e-10, rtol=0)
    np.testing.assert_allclose(loop, np.eye(3), atol=1e-10, rtol=0)
    np.testing.assert_allclose(angles, np.sqrt(3) / 2, atol=1e-10, rtol=0)
    np.testing.assert_allclose(dots, -1 / np.sqrt(5), atol=1e-10, rtol=0)
    np.testing.assert_allclose(links, 1, atol=1e-10, rtol=0)
    assert max(residuals) < 1e-10
    assert abs(np.trace(control) - 1 - np.sqrt(3)) < 1e-10
    assert abs(delta[r, c]) > 0.1
    return dict(
        condition=max(float(np.linalg.cond(a)) for a in bases.values()),
        smallest_singular=min(
            float(np.linalg.svd(a, compute_uv=False)[-1]) for a in bases.values()
        ),
        hold_cosines=angles,
        local_axis_cosines=dots,
        transfer_cosines=links,
        max_transfer_defect=max(residuals),
        loop_traces=dict(
            bare=float(np.trace(uncorrected)),
            compensated=float(np.trace(loop)),
            skipped=float(np.trace(control)),
        ),
        sensitivity=dict(
            first=CONTACTS[0][c],
            last=CONTACTS[0][r],
            compensated=archive["compensated"]["probabilities"][r][c],
            skipped=archive["skipped"]["probabilities"][r][c],
        ),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result = {}
    for s in [-1, 1]:
        archive = {}
        for i, j in pairwise(FACE):
            archive[f"base_{i}"] = table([i], s)
            for a in CONTACTS[i]:
                archive[f"hold_{i}_{a}"] = table([i], s, extra=a)
            archive[f"move_{i}_{j}"] = table([i, j], s)
        archive["compensated"] = table(FACE, s, compensate=True)
        archive["step"] = table([0, 1], s, compensate=True)
        archive["step_wait"] = table([0, 1], s, compensate=True, skip=0)
        assert archive["step"]["bills"] == archive["step_wait"]["bills"]
        archive["skipped"] = table(FACE, s, compensate=True, skip=0)
        archive["bare"] = table(FACE, s)
        assert archive["compensated"]["bills"] == archive["skipped"]["bills"]
        result[str(s)] = dict(records=archive, inference=infer(archive))
    return result


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Polarization records changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
