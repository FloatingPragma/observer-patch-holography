"""Opposite vacancy circuits with the same paid work and a fresh two-contact relay."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch
from .ring_locality import addresses

RECEIPT = Path(__file__).with_suffix(".json")
PORTS = {
    "+": [1, 5, 5, None, None, 5, None, None, 1, 0, 5, None],
    "-": [5, 0, 1, None, None, 5, None, None, 5, 5, 1, None],
}
BASIS = np.eye(5, dtype=complex)
RING = set(range(5))


def check(x, y):
    np.testing.assert_allclose(x, y, atol=2e-13, rtol=1e-13)


def matrices():
    """Divide out the ready amplitude at the upper score at each tick."""
    r = np.diag(np.exp((0.5 - 1j) * law.BETA * (law.SCORES - law.GAMMA)))
    out = {}
    for sign, word in PORTS.items():
        a = np.eye(5)
        for p in word:
            a = r @ a
            if p is not None:
                a = law.pulse(p, pi / 6) @ a
        out[sign] = a
    return r, out


def opening(graph, ray, listeners=True):
    loads = np.ones(20, int)
    loads[[0, 3]], loads[[1, 10]] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[3] = 8
    sim.energy2 = sim.total()
    sim.hands[:] = BASIS[4]
    sim.hands[3] = ray
    if listeners:
        sim.hands[[8, 17, 18]] = BASIS[0]
    sim.check()
    return sim


def visit(sim, op, selected):
    """All ready, optionally specifying work 3 and phase 4 on each new single."""
    n = len(sim.actors(op))
    k = 0
    if op.kind == "load":
        a, b = sim.actors(op)
        k = abs(int(sim.load[a] - sim.load[b]))
    branch = Branch([0] * n + ([2] * k + [4] * k if selected else []))
    rec, ans = sim.compare(op, branch)
    assert all(a["answer"] == "ready" for a in ans[:n])
    if selected:
        assert len(ans) == n + 2 * k
    p = 1.0
    for item, i in zip(ans, branch.indices, strict=True):
        p *= item["probabilities"][i]
    assert p > 0
    return rec, float(p)


def circuit(sim, sign, selected=True):
    """One closed route, starting just after the first cancellation or a face marker."""
    assert sign in PORTS
    p, a, b, q = (4, 0, 1, 2) if sign == "+" else (2, 1, 0, 4)
    state = [s.copy() for s in (sim.load, sim.reserve2, sim.electric)]
    holder = 3
    travel, prices, ports, moves, steps, cost = [], [], [], [3], [], []
    chance = 1.0

    def step(op, outcome):
        nonlocal holder, chance
        homes = sim.actors(op)
        old = holder
        rec, prob = visit(sim, op, selected)
        chance *= prob
        assert rec["outcome"] == outcome
        old_prices, new_prices = rec["before"]["reserve2"], rec["after"]["reserve2"]
        port = None
        if outcome == "odd":
            port = int(sim.mesh.port[op.index])
            holder = homes[1 - homes.index(old)]
            assert sim.load[holder] == 0 and sim.load[old] == 1
            moves.append(holder)
            cost.append((sum(old_prices) - sum(new_prices)) // 2)
        if old in homes:
            travel.append(
                [
                    outcome,
                    int(old_prices[homes.index(old)]),
                    int(new_prices[homes.index(holder)]),
                ]
            )
            ports.append(port)
        # Price traces are compared without addresses, in donor or moving order.
        if len(homes) == 2:
            first = old if outcome == "odd" else homes[op.choice]
            k = homes.index(first)
            prices.append(
                [
                    outcome,
                    old_prices[k],
                    old_prices[1 - k],
                    new_prices[k],
                    new_prices[1 - k],
                ]
            )
        else:
            prices.append([outcome, *old_prices, *new_prices])
        steps.append([op.kind, int(op.index), int(op.choice)])

    def pay(i, j):
        step(event(sim, tuple(sorted((i, j))), int(i > j), "reserve"), "transferred")

    def move(i, j):
        assert holder == i
        step(event(sim, tuple(sorted((i, j))), int(i < j)), "odd")

    pay(a, p)
    pay(b, a)
    move(3, p)
    move(p, a)
    if sign == "+":
        move(0, 4)
        pay(0, 4)
        pay(4, 0)
        move(4, 0)
    else:
        move(1, 0)
        pay(1, 0)
        pay(0, 4)
        move(0, 4)
    assert int(sim.electric @ sim.cycles[:, 0]) == (3 if sign == "+" else -3)
    step(law.Opportunity("face", 0, 3), "released")
    pay(3, 4)
    pay(3, 2)
    pay(2, 1)
    pay(4 if sign == "+" else 1, 0)
    if sign == "+":
        move(0, 1)
        move(1, 2)
        move(2, 3)
    else:
        move(4, 0)
        move(0, 4)
        move(4, 3)
    pay(q, b)
    pay(b, a)
    step(law.Opportunity("face", 0, 0), "stable")
    assert holder == 3 and ports == PORTS[sign]
    assert cost == [1, 1, -1, 1, 1, -1, -1]
    for was, now in zip(state, (sim.load, sim.reserve2, sim.electric), strict=True):
        assert np.array_equal(was, now)
    if selected:
        check(abs(sim.hands[[0, 1, 2, 4], 4]), 1)
    return dict(
        path=moves, prices=prices, travel=travel, steps=steps, probability=chance
    )


def tick(sim, h):
    return float(
        sim.readiness_amplitudes(sim.store_levels(h))[0] @ abs(sim.hands[h]) ** 2
    )


def relay(sim, j, erase=False):
    """Hide both partners' answers. Sum all 16 branches of the two comparisons."""
    assert j in (17, 18)
    r8 = rj = total = 0.0
    # Joint masses for the two shared outcomes and the next private tick.
    shared = np.zeros((2, 2))
    private = np.zeros((2, 2))
    for u, v, x, y in product(range(2), repeat=4):
        copy = deepcopy(sim)
        rec, first = copy.compare(event(copy, (3, 8), 0), Branch((u, v)))
        assert rec["outcome"] == ("waiting" if u or v else "odd")
        assert rec["before"] == rec["after"]
        if erase:
            copy.hands[8] = BASIS[0]
        rec, second = copy.compare(event(copy, (8, j), 1), Branch((x, y)))
        assert rec["outcome"] == ("waiting" if x or y else "quiet")
        assert rec["before"] == rec["after"]
        prob = 1
        for ans, i in zip(first + second, (u, v, x, y), strict=True):
            prob *= ans["probabilities"][i]
        r8 += prob * (1 - x)
        next_ready = tick(copy, j)
        rj += prob * next_ready
        indices = (int(rec["outcome"] == "quiet"), int(not (u or v)))
        shared[indices] += prob
        private[indices] += prob * next_ready
        total += prob
    check(total, 1)
    assert np.all(shared > 0)
    a, z = exp(-3.5 / 16), exp(-3 / 16)
    d = (exp(1 / 16) - 1) * 6 * (2 - sqrt(3)) / 25
    check(private / shared, [[z, z], [z * (1 + d * (j == 17))] * 2])
    check(shared[1] / shared.sum(axis=0), [a * z, a * z * (1 + d * (not erase))])
    check(shared[1].sum(), z * r8)
    return float(r8), float(rj), float(shared[1].sum())


def run(graph, w, start, selected):
    ray = BASIS[start]
    sim = opening(graph, ray)
    ops = [event(sim, (0, 1), 0)]
    _, mass = visit(sim, ops[0], selected)
    r, matrices_by_sign = matrices()
    for sign in w:
        trial = circuit(sim, sign, selected)
        ops.extend(law.Opportunity(*s) for s in trial["steps"])
        ray = matrices_by_sign[sign] @ ray
        mass *= trial["probability"]
    ops.append(event(sim, (3, 8), 0, "reserve"))
    rec, p = visit(sim, ops[-1], selected)
    assert rec["outcome"] == "transferred"
    mass *= p
    ray = r @ ray
    prob3 = tick(sim, 3)
    a, z = exp(-3.5 / 16), exp(-3 / 16)
    check(
        prob3,
        a
        * np.vdot(r @ ray, r @ ray).real
        / np.vdot(ray, ray).real
        * exp(law.GAMMA / 16),
    )
    d = (exp(1 / 16) - 1) * 6 * (2 - sqrt(3)) / 25
    p8, p17, quiet = relay(sim, 17)
    check(p8, a * (1 + d * a * prob3))
    check(p17, z * (1 + d * z * p8))
    if w in ("+", "-") and start == 0:
        check(relay(sim, 18), [p8, z, quiet])
        check(relay(sim, 17, True), [a, z * (1 + d * z * a), a * z])
    # Sum the orders consistent with each participant's consecutive questions.
    ops.extend([event(sim, (3, 8), 0), event(sim, (8, 17), 1)])
    return dict(
        word=w,
        start=start,
        p3=prob3,
        p8=p8,
        p17=p17,
        quiet=quiet,
        log10_joint=float(np.log10(mass * addresses(sim, ops))),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    seed = opening(graph, BASIS[0])
    assert touch(seed, RING) == F(3, 8)
    visit(seed, event(seed, (0, 1), 0), True)
    plus, minus = [circuit(deepcopy(seed), s) for s in "+-"]
    assert plus["travel"] == minus["travel"] and plus["prices"] == minus["prices"]
    rows = [run(graph, w, i, True) for i in (0, 1, 4) for w in ("+", "-", "+-", "-+")]
    for row in rows[:2]:
        alt = run(graph, row["word"], row["start"], False)
        check(
            [alt[k] for k in ("p3", "p8", "p17")], [row[k] for k in ("p3", "p8", "p17")]
        )
    assert rows[1]["p17"] - rows[0]["p17"] > 3e-8
    assert rows[2]["p17"] - rows[3]["p17"] > 1e-8
    assert rows[4]["p17"] - rows[5]["p17"] > 5e-8
    check([r["p17"] for r in rows[8:]], rows[8]["p17"])
    return dict(plus=plus, minus=minus, rows=rows)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Circuit clock readings changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
