"""Finite predictions for the first certified movement or two ready answers on Duet L0."""

from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
import json
from math import ceil, exp, log, sqrt
from pathlib import Path
import sys

import numpy as np

from ...geometry import ball
from ..energy_clock import prepare
from ..face_signal.rates import settings
from ...quantum.instrument import Branch, event
from ...receipts import same

PATH = (0, *prepare.PATHS[1])
SLOTS = Counter(settings())
L = 3 - sqrt(5)
P6, Z = exp(-L / 32), exp(-1 / 32)
Q = P6 * Z
B = 1 - L**2 / 2
OUT = Path(__file__).with_suffix(".json")


def payment(sim, a, b):
    op = event(sim, sorted((a, b)), int(a > b), "reserve")
    record, answers = sim.compare(op, Branch((0, 0)))
    assert record["outcome"] == "transferred" and SLOTS[op] == 2
    return op, record, np.prod([r["probabilities"][0] for r in answers])


def release(d, writer):
    sim = prepare.prepare(writer, "A")
    for a, b in zip(PATH[1:d], PATH[2 : d + 1]):
        payment(sim, a, b)
    for i in range(20):
        holds = i in (0, PATH[d])
        assert sim.reserve2[i] == 6 + holds
        prices = sim.readiness_amplitudes(sim.store_levels(i))[0]
        np.testing.assert_allclose(prices[3:], Q if holds else P6, rtol=0, atol=1e-13)
    return sim


def bridge(sim, path):
    """Probability after the leading event. Both orientations, all answers retained."""
    laws = {op: set(sim.actors(op)) for op in SLOTS}
    chance = F(1)
    for remaining in range(len(path) - 1, 0, -1):
        a, b = path[-remaining - 1], path[-remaining]
        pair = {a, path[-1]}
        w = sum(k for op, k in SLOTS.items() if pair <= laws[op])
        union = sum(k for op, k in SLOTS.items() if pair & laws[op])
        win = sum(
            k for op, k in SLOTS.items() if op.kind == "load" and laws[op] == {a, b}
        )
        assert w == (80, 25, 0, 0, 0)[remaining - 1] and union == 330 - w and win == 26
        chance *= F(win, union)
    return chance


def local_questions(sim, proposals):
    """Project a branch to local questions. Event names support only equality."""
    records = [[] for _ in range(20)]
    for op in proposals:
        homes = frozenset(sim.actors(op))
        question = (object(), op.kind, homes)
        for h in homes:
            records[h].append(question)
    return records


def certify(local, path):
    """Check timing for a scored start using only the participants' local sequences."""
    start, end = path[0], path[-1]
    if not local[start] or not local[end]:
        return False
    lead = prev = local[start][0]
    shared = end in lead[2]
    if shared and local[end][0] != lead:
        return False
    for a, b in zip(path, path[1:]):
        seq = local[a]
        ix = seq.index(prev) + 1
        if ix >= len(seq):
            return False
        prev = seq[ix]
        if prev[1] != "load" or prev[2] != {a, b}:
            return False
    ix = int(shared)
    return ix < len(local[end]) and local[end][ix] == prev


def links(sim, path):
    return [event(sim, sorted((u, v)), 0) for u, v in zip(path, path[1:])]


def shared_slots(sim, path, marks):
    pair = {path[0], path[-1]}
    total = 0
    for op, k in SLOTS.items():
        homes = sim.actors(op)
        if op.kind not in marks or not pair <= set(homes):
            continue
        # The mark survives even when all three other face actors wait.
        row, answers = deepcopy(sim).compare(
            op, Branch([int(h not in pair) for h in homes])
        )
        participants = [
            r for r in answers if r["kind"] == "readiness" and r["home"] in pair
        ]
        assert len(participants) == 2 and all(
            r["answer"] == "ready" for r in participants
        )
        assert (
            abs(np.prod([r["probabilities"][0] for r in participants]) - Q**2) < 1e-13
        )
        assert (row["outcome"] == "waiting") == (op.kind == "face")
        chain = [op, *links(sim, path)]
        assert certify(local_questions(sim, chain), path)
        # The same shared mark fails if its far holder had an earlier question.
        prior = event(sim, sorted((path[-1], PATH[len(path)])), 0)
        assert not certify(local_questions(sim, [prior, *chain]), path)
        total += k
    return total


def audit(d, n, adj, writer="A", marks=("load", "face")):
    sim = release(d, writer)
    path = PATH[: d + 1]
    chance = bridge(sim, path)
    assert chance == bridge(sim, path[::-1])
    i, j = path[0], path[-1]
    P, H = (n[i] + n[j]) / 2, (n[i] - n[j]) / 2
    steps, weights = [], []
    raw = 0.0
    for a, b in ((i, j), (j, i)):
        route = path if a == i else path[::-1]
        loads = links(sim, route)
        for c in adj[a]:
            op, _, prob = payment(deepcopy(sim), a, c)
            assert certify(local_questions(sim, [op, *loads]), route)
            assert abs(prob - Q * (Q if c == b else P6)) < 1e-13
            raw += 2 * prob
            weights.append(2 * prob / (Z if c == b else 1))
            steps.append((n[c] - n[a]) / 2)
            if d == 1:
                assert abs(P @ steps[-1] - (0 if c == b else -1 / 6)) < 1e-12
    M = shared_slots(sim, path, marks)
    steps = np.array([*steps, np.zeros(3)])
    weights = np.array([*weights, M * Q**2])
    weights /= weights.sum()
    alpha = 1 - weights[-1]
    assert abs(alpha - 12 / (12 + M * Z)) < 1e-12
    mean = weights @ steps
    np.testing.assert_allclose(mean, -alpha * L * P / 6, atol=1e-13, rtol=0)
    K = B + (1 - B) * alpha
    for x, k in ((steps, B), (steps - mean, K)):
        tensor = 18 * x.T @ (x * weights[:, None]) / alpha
        expected = np.eye(3) - k * np.outer(P, P) - B * np.outer(H, H)
        np.testing.assert_allclose(tensor, expected, atol=1e-12, rtol=0)
    return dict(
        d=d,
        marks=M,
        bridge=str(chance),
        accepted=float(chance) * (raw + M * Q**2) / (330 - (80, 25, 0, 0, 0)[d - 1]),
        move=alpha,
        K=K if d < 5 else None,
    )


def ambiguity(n):
    indices = []
    histories = []
    for order in (((0, 4), (2, 9)), ((2, 9), (0, 4))):
        sim = release(2, "A")
        rows = [payment(sim, a, b) for a, b in order]
        histories.append({op: record for op, record, _ in rows})
        a, c = order[0]
        indices.append((n[0] + n[2]) @ (n[c] - n[a]) / 4)
        loads = [event(sim, [0, 1], 0), event(sim, [1, 2], 0)]
        if a == 2:
            loads.reverse()
        route = PATH[:3] if a == 0 else PATH[:3][::-1]
        assert not certify(
            local_questions(sim, [rows[0][0], rows[1][0], *loads]), route
        )
    assert histories[0] == histories[1] and abs(indices[0] - indices[1]) > 0.1
    return indices


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    _, adj, n = ball.bearings()
    cases = [audit(d, n, adj) for d in range(1, 6)]
    assert same([audit(d, n, adj, "B") for d in range(1, 6)], cases)
    controls = [audit(1, n, adj, marks=m) for m in (("load",), ("face",), ())]
    alpha = (0.75 - B) / (1 - B)
    gap = alpha - cases[0]["move"]
    assert 223606**2 < 5 * 100000**2 < 223607**2
    bmax = 1 - (3 - F(223607, 100000)) ** 2 / 2
    upper = bmax + (1 - bmax) * 12 / (12 + 76 * F(31, 32))
    assert upper < F(3, 4)
    return dict(
        cases=cases,
        controls=controls,
        disjoint=ambiguity(n),
        raw_K=B,
        target_move=alpha,
        threshold_z=12 * (1 - alpha) / (76 * alpha),
        z=Z,
        gap_move=gap,
        gap_K=0.75 - cases[0]["K"],
        K_upper=str(upper),
        accepted_for_one_percent=ceil(log(100) / (2 * Z**2 * gap**2)),
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Duet width comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
