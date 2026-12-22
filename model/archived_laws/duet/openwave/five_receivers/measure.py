"""Recover a six-column complex transport response from real detector probabilities."""

from copy import deepcopy
from functools import cache
from itertools import product
import json
from math import pi
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.impulse.audit import finish
from model.candidate_laws.duet.openwave.impulse.word import factor
from model.candidate_laws.duet.quantum.instrument import Branch, event, pair_branches
from model.candidate_laws.duet.receipts import same

GRAPH = law.graph()
SINK = (6, 5, 9, 8, 7)
WORDS = ("", "--", "-+-", "-++", "++-", "+++")
Q2 = 17
E = np.eye(5, dtype=complex)
PAIRS = tuple(product(range(3), (3, 4)))
INPUTS = np.array(
    [(E[a] + 1j**k * E[b]) / np.sqrt(2) for a, b in PAIRS for k in range(4)]
).T
RECEIPT = Path(__file__).with_name("receipt.json")
CHALLENGE = [0, 4, 3, 2, 1, 0, 4, 0, 1, 2]


def opening(sign, start):
    loads = np.ones(20, int)
    loads[list(SINK)] -= sign
    loads[start] += sign
    sim = law.ExponentialRepair(loads, *GRAPH)
    sim.reserve2[:] = Q2
    sim.energy2 = sim.total()
    sim.hands[:] = E[4]
    return sim


def offers(path, sign, extra, word):
    """Local journals through the cancellation. Indices 0,1 mean ready, wait."""
    for a, b in zip(path, path[1:]):
        yield a, b, int((a > b) == (sign > 0)), (0, 0, 2, 4)
    a = path[-1]
    for action in extra + word:
        if action in ("R", "W"):
            # Same external question, partner always waits. No cancellation yet.
            yield a, SINK[a], int(sign < 0), (int(action == "W"), 1)
            continue
        assert action in "rw+-"
        b = (a + (-1 if action == "-" else 1)) % 5
        replies = {"r": (0, 1), "w": (1, 0)}.get(action, (0, 0))
        yield a, b, int((a > b) != (sign > 0)), replies[:: 1 if a < b else -1]
    yield a, SINK[a], int(sign < 0), (0, 0)


def inject(a, b):
    return np.kron(E, E[4, :, None]) if a < b else np.kron(E[4, :, None], E)


def step(sim, contact):
    """Contract a native branch with the upper spectator. Keep its weight."""
    a, b, bit, answers = contact
    op = event(sim, sorted((a, b)), bit)
    branches, record = pair_branches(sim, op)
    if 1 not in answers[:2]:
        assert sim.apply(op) == record and record["outcome"] == "odd"
    moving = len(answers) == 4
    if b == SINK[a]:
        assert answers[1] == 1 and sim.load[b] == 2 - sim.load[a] != 1
    else:
        assert sim.load[b if moving else a] != 1 and sim.load[a if moving else b] == 1
    block = (branches[answers] @ inject(a, b)).reshape(5, 5, 5)
    # Separate spectator axis, then outgoing carrier and incoming carrier.
    if (a < b) == moving:
        block = block.transpose(1, 0, 2)
    u, s, v = np.linalg.svd(
        block.transpose(1, 0, 2).reshape(5, 25), full_matrices=False
    )
    assert s[0] > 0 and s[1] < 1e-13 and np.linalg.norm(u[:3, 0]) < 1e-13
    if moving:
        assert abs(u[4, 0]) > 1 - 1e-13
    return op, s[0] * v[0].reshape(5, 5)


@cache
def effects(a, sign, price):
    """External edge still blank. Sum both work readings and the other tag."""
    sim = opening(sign, a)
    sim.reserve2[a] = price
    sim.energy2 = sim.total()
    b = SINK[a]
    op = event(sim, (a, b), int(sign < 0))
    branches, record = pair_branches(sim, op)
    assert record["outcome"] == "strict"
    out = np.zeros((5, 5, 5), complex)
    for key, matrix in branches.items():
        if key[:2] == (0, 0):
            k = matrix @ inject(a, b)
            out[key[-1]] += k.conj().T @ k
    return op, out


def unit(matrix):
    return matrix / np.linalg.norm(matrix, axis=1)[:, None]


def complex_rows(prob):
    f = (prob[:, 0] - prob[:, 3]).reshape(6, 6, 4)
    return (f[:, :, 0] - f[:, :, 2] + 1j * (f[:, :, 1] - f[:, :, 3])) / 2


def table(path, sign, extra="", phase=0.0, score_phase=0.0):
    """No normalization by preparation-dependent route success."""
    sim = opening(sign, path[0])
    j = path[-1]
    prefix = list(offers(path, sign, extra, ""))[:-1]
    ops, bills = [], []
    states = INPUTS.copy()
    for contact in prefix:
        before = sim.reserve2.sum()
        op, k = step(sim, contact)
        if len(contact[-1]) == 4:
            bills.append(int(before - sim.reserve2.sum()) // 2)
        ops.append(op)
        states = k @ states
    states[:3] *= np.exp(1j * phase)
    states[1:3] *= np.exp(1j * score_phase)
    if tuple(path) in ((0, 1, 0), (0, 4, 0), (0, 1, 0, 4, 0), (0, 4, 0, 1, 0)):
        assert np.array_equal(sim.initial, sim.load)
        assert not sim.electric.any() and (sim.reserve2 == Q2).all()

    probs, lottery = [], []
    for word in WORDS:
        det = deepcopy(sim)
        x = states
        questions = ops.copy()
        for contact in list(offers([j], sign, "", word))[:-1]:
            op, k = step(det, contact)
            questions.append(op)
            x = k @ x
        op, responses = effects(j, sign, int(det.reserve2[j]))
        assert det.electric[op.index] == 0 and det.reserve2[SINK[j]] == Q2
        assert det.apply(op)["outcome"] == "strict"
        assert set(det.load - 1) == {0, -sign}
        det.budget_check()
        lottery.append(float(factor(sim, questions + [op])))
        probs.append(((responses @ x) * x.conj()).sum(axis=1).real)
    prob = np.array(probs)
    assert prob.min() >= -1e-14 and prob.sum(axis=1).max() < 1
    return prob, np.array(lottery), bills


def angle(z):
    return float(np.angle(np.linalg.slogdet(z)[0]))


def wrap(x):
    return float(np.angle(np.exp(1j * x)))


def prediction(sign, ticks, holds, moves, cost):
    return wrap(
        law.BETA * (6 * law.GAMMA - 4) * ticks
        + 5 * sign * (pi * (holds - moves) + moves - cost) / 6
    )


def routes():
    for d in (1, -1):
        for length in range(1, 7):
            yield [(d * k) % 5 for k in range(length + 1)], ""
    for path in ([0, 1, 0], [0, 4, 0], [0, 1, 0, 4, 0], [0, 4, 0, 1, 0]):
        yield path, ""
    for extra in ("r", "w", "+", "w-r"):
        yield [0, 1, 2], extra
    yield CHALLENGE, ""
    yield [0, 4, 3, 2, 1, 2, 1], ""


def blank_maps(sign, local):
    """Correct only the known half-unit price shifts in one-step analysis."""
    maps = {}
    for a, d in product(range(5), (-1, 1)):
        b = (a + d) % 5
        z = complex_rows(table([a, b], sign)[0])
        back = "-" if d == 1 else "+"
        count = np.array([1 + len(w) + w.count(back) for w in WORDS])
        gains = np.exp(law.BETA * count / 2)
        maps[a, b] = np.linalg.solve(local[b], z / gains[:, None])
    return maps


def transport(path, maps):
    out = np.eye(6)
    for a, b in zip(path, path[1:]):
        out = maps[a, b] @ out
    return out


def infer(path, data, local, maps):
    """Route labels, detector data and blank calibrations only. Withhold bills."""
    predicted = local[path[-1]] @ transport(path, maps)
    ref, observed = unit(predicted), unit(data)
    phase = float(np.angle(np.vdot(ref, observed)))
    np.testing.assert_allclose(observed, np.exp(1j * phase) * ref, rtol=0, atol=1e-10)
    return phase


def tick(path, maps, paid):
    """Predict all six input pairs from the blank tables and inferred cost."""
    r = transport(path, maps)
    target = law.BETA * (2 - 3 * law.GAMMA) * (len(path) - 1)
    r *= np.exp((target - np.linalg.slogdet(r)[1]) / 6)
    weights = (abs(r.reshape(3, 2, 6)) ** 2).sum(axis=1)
    price = (Q2 - paid) / 2
    rates = np.exp(law.BETA * (np.array([0, 1, 1, law.GAMMA]) - price))
    return (rates[:3] @ weights + rates[3]) / (weights.sum(axis=0) + 1)


def check_tick(path, sign, rates):
    """Replay the travelling records and read the very next unselected answer."""
    j = path[-1]
    for i, launch in enumerate(INPUTS.T):
        sim = opening(sign, path[0])
        sim.hands[path[0]] = launch
        for a, b, bit, answers in list(offers(path, sign, "", ""))[:-1]:
            sim.compare(event(sim, sorted((a, b)), bit), Branch(answers))
        # The readiness law precedes any action and is independent of the
        # proposal type or partners. Inspect it on a representative offer.
        _, logs = sim.compare(event(sim, (j, SINK[j]), 0), Branch((1, 1)))
        assert logs[0]["home"] == j
        np.testing.assert_allclose(
            logs[0]["probabilities"][0], rates[i // 4], rtol=0, atol=1e-11
        )


def native(path, sign, extra, prob, indices):
    """Independent sequential executable. No reduction to the six-column map."""
    for k, i in indices:
        sim = opening(sign, path[0])
        sim.hands[path[0]] = INPUTS[:, i]
        prefix = 1.0
        *before, last = offers(path, sign, extra, WORDS[k])
        for a, b, bit, answers in before:
            op = event(sim, sorted((a, b)), bit)
            _, logs = sim.compare(op, Branch(answers))
            for log, choice in zip(logs, answers, strict=True):
                prefix *= log["probabilities"][choice]
        a, b, bit, _ = last
        assert a < b
        op = event(sim, (a, b), bit)
        total = np.zeros(5)
        # At strict repair the other input is pure upper. Its controlled
        # minus sign factors, so receiver marginals ignore the other answers.
        for work in range(3):
            end = deepcopy(sim)
            row, logs = end.compare(op, Branch((0, 0, 2, work)))
            assert row["outcome"] == "strict" and logs[-1]["home"] == b
            p = prefix * logs[0]["probabilities"][0] * logs[1]["probabilities"][0]
            total += (
                p * logs[3]["probabilities"][work] * np.array(logs[-1]["probabilities"])
            )
        np.testing.assert_allclose(total, prob[k, :, i], rtol=1e-10, atol=1e-17)
        finish(end, -sign)


def evaluate(sign):
    local = [complex_rows(table([j], sign)[0]) for j in range(5)]
    maps = blank_maps(sign, local)
    raw, rows = {}, {}
    for path, extra in routes():
        prob, lottery, bills = table(path, sign, extra)
        m, h = len(bills), extra.count("-") + extra.count("+")
        n = m + h + extra.count("r")
        work = sum(bills)
        z = complex_rows(prob)
        cal = local[path[-1]]
        theta = wrap(angle(unit(z)) - angle(unit(cal)))
        expected = prediction(sign, n, h, m, work)
        assert abs(wrap(theta - expected)) < 2e-11
        assert abs(wrap(angle(z * lottery[:, None]) - angle(z))) < 2e-11
        singular = np.linalg.svd(unit(z), compute_uv=False)
        hits = prob.sum(axis=1) * lottery[:, None]
        key = "".join(map(str, path)) + extra
        raw[key] = prob
        rows[key] = dict(
            n=n,
            holds=h,
            bills=bills,
            work=work,
            angle=theta,
            least=float(singular[-1]),
            min_free_hit=float(hits.min()),
            max_free_hit=float(hits.max()),
        )
        if not extra:
            phase = infer(path, z, local, maps)
            assert abs(phase - 5 * sign * (m - work) / 36) < 1e-10
            rows[key]["relative"] = phase
        native(path, sign, extra, prob, [(5, 0)])
    # Set the phase unit on the immediate refund, then read all other costs.
    slope = rows["010"]["relative"] / 2
    for key, row in rows.items():
        if "relative" in row:
            paid = row["n"] - row["relative"] / slope
            assert abs(paid - row["work"]) < 1e-9
            row["decoded"] = round(paid, 7)
            path = list(map(int, key))
            rates = tick(path, maps, round(paid))
            check_tick(path, sign, rates)
            row["ready"] = rates.tolist()
    native(CHALLENGE, sign, "", raw["0432104012"], [(0, i) for i in range(24)])
    a, b = [complex_rows(raw[key]) for key in ("010", "040")]
    ab, ba = [complex_rows(raw[key]) for key in ("01040", "04010")]
    for u, v, target in ((a, b, ab), (b, a, ba)):
        np.testing.assert_allclose(
            v @ np.linalg.solve(local[0], u), target, rtol=2e-10, atol=1e-16
        )
    delta = np.linalg.norm(unit(ab) - unit(ba))
    assert delta > 0.01 and abs(wrap(angle(ab) - angle(ba))) < 2e-11
    change = np.subtract(rows["01040"]["ready"], rows["04010"]["ready"])
    assert max(abs(change)) > 1e-5
    diff = raw["01040"] - raw["04010"]
    k, tag, i = map(int, np.unravel_index(abs(diff).argmax(), diff.shape))
    order = dict(
        distance=float(delta),
        tick_gap=float(max(abs(change))),
        holds=WORDS[k],
        tag=tag,
        pair=list(PAIRS[i // 4]),
        quarter=i % 4,
        ab=float(raw["01040"][k, tag, i]),
        ba=float(raw["04010"][k, tag, i]),
    )
    for key in ("01040", "04010"):
        native(list(map(int, key)), sign, "", raw[key], [(k, i)])
    base = complex_rows(raw["012"])
    for phase in (pi / 12, pi / 3):
        test = complex_rows(table([0, 1, 2], sign, phase=phase)[0])
        np.testing.assert_allclose(test, np.exp(1j * phase) * base, atol=1e-14)
        assert abs(wrap(angle(test) - angle(base) - 6 * phase)) < 2e-11
        assert np.linalg.norm(unit(test) - unit(base)) > 0.5
    return dict(
        local_min=[float(np.linalg.svd(unit(x), compute_uv=False)[-1]) for x in local],
        order=order,
        routes=rows,
    )


def collect():
    return {str(s): evaluate(s) for s in (1, -1)}


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    print({k: v["order"] for k, v in verify().items()})
