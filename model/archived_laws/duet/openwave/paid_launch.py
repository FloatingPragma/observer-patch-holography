"""How a fixed-score phase changes the first real payment under free Duet proposals."""

from copy import deepcopy
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from .quiet_arms import PAULI, check
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ACTIVE = (0, 4, 6)
TARGETS = (1, 4, 6)


def opening():
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    sim.reserve2.fill(6)
    sim.reserve2[0] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.hands[list(ACTIVE)] = np.eye(5)[0]
    sim.hands[0] = np.eye(5)[1]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def product(blocks, identity):
    a, b, c = [blocks.get(i, identity) for i in ACTIVE]
    return np.kron(a, np.kron(b, c))


def lift(v):
    return np.kron(v, v.conj())


def inputs():
    ground = np.eye(9)[0]
    rows = []
    for a in (np.eye(2) / 2, *PAULI):
        src = np.zeros((3, 3), complex)
        src[1:, 1:] = a
        rows.append(np.kron(src.ravel(), np.kron(ground, ground)))
    return np.array(rows).T


def instrument(sim, turns=True, censor=False):
    """600 times I minus the map for one proposal on which no payment occurs."""
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    f = {i: sim.readiness_amplitudes(sim.store_levels(i)) for i in (*ACTIVE, 1)}
    d = f[1][0][4]
    r = {i: np.diag(f[i][1][0][:3]) for i in ACTIVE}
    passive = {i: lift(f[i][1][0][:3]) + lift(f[i][1][1][:3]) for i in ACTIVE}
    identity = np.ones(9)
    tr = np.eye(3).ravel()
    trace = product({}, tr)
    pay = {}

    def both(i):
        return np.diag(f[i][0][:3]).ravel()

    rate = float(touch(sim, {0}) * 600)
    assert rate == 82.5
    clocks = np.array([rate * trace, rate * product({0: both(0)}, tr)])
    diagonal = np.zeros(729, complex)
    matrix = np.zeros((729, 729), complex)
    for face in sim.face_homes:
        if censor and 1 in face:
            diagonal += 12.5
            continue
        diagonal += 12.5 * (
            1 - product({h: passive[h] for h in face if h in ACTIVE}, identity)
        )
    for j, pair in enumerate(sim.mesh.pair):
        if censor and 1 in pair:
            diagonal += 15
            continue
        sites = [h for h in ACTIVE if h in pair]
        if not sites:
            continue
        diagonal += 15 * (1 - product({h: passive[h] for h in sites}, identity))
        peer = 1 if len(sites) == 2 else d
        hit = peer * product({h: np.diag(lift(r[h])) for h in sites}, identity)
        if 0 in sites:
            # One reserve orientation pays. Resolve the receiver's ready
            # output by score only for computing a later independent reply.
            to = int(sum(pair))
            diagonal += hit
            if to == 1:
                pay[to] = [d * product({0: both(0)}, tr)]
            else:
                pay[to] = [
                    product({0: both(0), to: both(to) * np.diag(mask).ravel()}, tr)
                    for mask in ((1, 0, 0), (0, 1, 1))
                ]
        if turns:
            active = 0
            for bit, sign in enumerate((-1, 1)):
                record = deepcopy(sim).apply(law.Opportunity("load", j, bit))
                if record["outcome"] == "insufficient_reserve":
                    continue
                active += 1
                if record["before"]["load"] != record["after"]["load"]:
                    # In the incoming-sign test a refund competes with payment.
                    assert (
                        not censor
                        and tuple(pair) == (0, 1)
                        and record["outcome"] == "odd"
                    )
                    pay["return"] = [6.5 * pay[1][0]]
                    continue
                ops = {}
                for h in sites:
                    theta = (1 if h == pair[0] else -1) * sign * pi / 6
                    u = law.pulse(int(sim.mesh.port[j]), theta)
                    check(u[:3, 3:], 0)
                    ops[h] = lift(u[:3, :3] @ r[h])
                matrix -= 6.5 * peer * product(ops, np.eye(9))
            diagonal += 6.5 * active * hit
    matrix[np.diag_indices(729)] += diagonal
    if censor:
        pay[1] = [rate * trace]
    outcomes = np.array(
        [row for h in TARGETS for row in pay[h]] + pay.get("return", [])
    )
    check(trace @ matrix, outcomes.sum(axis=0))
    assert np.isclose(d, np.exp((law.GAMMA - 3) / 16))
    return matrix, outcomes, clocks


def responses(sim, turns=True):
    matrix, outcomes, clocks = instrument(sim, turns)
    v = inputs()
    visits = np.linalg.solve(matrix, v)
    check(matrix @ visits, v)
    values = np.vstack([clocks, outcomes]) @ visits
    check(values.imag, 0)
    check(values[2:].sum(axis=0), [1, 0, 0, 0])
    return values.real


def arm(table, axis):
    def read(sign):
        z = table[:, 0] + sign * table[:, 1:] @ axis / 2
        return {
            "questions": float(z[0]),
            "ticks": float(z[1]),
            "1": [float(z[2])],
            "4": z[3:5].tolist(),
            "6": z[5:7].tolist(),
            "direction": float(sum(z[5:7]) - sum(z[3:5])),
            **({"refund": float(z[7])} if len(z) == 8 else {}),
        }

    return dict(axis=axis.tolist(), plus=read(1), minus=read(-1))


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sim = opening()
    table = responses(sim)
    n = np.cross(*table[:2, 1:])
    n /= np.linalg.norm(n)
    matched = arm(table, n)
    held = arm(table, np.array([2.0, -1.0, 3.0]) / np.sqrt(14))
    gain = closure(table)
    plus, minus = matched["plus"], matched["minus"]
    for key in ("questions", "ticks", "1"):
        check(plus[key], minus[key])
    assert plus["direction"] > 0 > minus["direction"]
    change = plus["direction"] - minus["direction"]
    assert 3.1758e-6 < change < 3.176e-6
    assert gain > 1.65
    return dict(
        matched=matched,
        held=held,
        change=change,
        gain=gain,
        control=controls(sim),
        table=table.tolist(),
    )


def closure(table):
    # Remove the receiver filter to count the same opportunity on both sides.
    g, m, d = np.exp((np.array([0, 1, law.GAMMA]) - 3) / 16)
    ratio = np.exp(-1 / 32)
    w = table[1] / 82.5
    check(table[2], d * w)
    for start in (3, 5):
        low, high = table[start : start + 2]
        check(low / g + high / m, w)
        check(
            ratio * (g * low + m * high), ratio * ((g + m) * (low + high) - g * m * w)
        )
    if len(table) == 8:
        check(table[7], 6.5 * d * w)
    return float(ratio * (g + m))


def controls(sim):
    from ..quantum.instrument import Branch, event

    base = responses(sim, False)
    check(base[:, 1:], 0)
    g, m, d = np.exp((np.array([0, 1, law.GAMMA]) - 3) / 16)
    check(base[[2, 3, 5], 0], np.array([d, g, g]) / (d + 2 * g))
    for k, other in ((4, 7), (6, 15)):
        for theta in (0, pi / 2, pi / 4):
            for bit in (0, 1):
                trial = deepcopy(sim)
                trial.hands[k, :3] = [np.cos(theta), 1j * np.sin(theta), 0]
                cost = trial.total()
                rec, answers = trial.compare(
                    event(trial, (0, k), bit, "reserve"), Branch((0, 0))
                )
                assert rec["outcome"] == (
                    "transferred" if bit == 0 else "empty_reserve"
                )
                assert trial.total() == cost and trial.reserve2[k] == 7 - bit
                pre = np.cos(theta) ** 2 * g + np.sin(theta) ** 2 * m
                check(answers[1]["probabilities"][0], pre)
                _, test = trial.compare(
                    event(trial, (k, other), 0, "reserve"), Branch((0, 0))
                )
                measured = test[0]["probabilities"][0]
                check(pre * measured, np.exp((bit - 1) / 32) * ((g + m) * pre - g * m))
    return dict(no_turn=base[[2, 3, 5], 0].tolist(), upper_tick_odds=float(d / 82.5))


def verify():
    data = collect()
    recorded = json.loads(RECEIPT.read_text())
    # The matched axis is obtained by normalizing a small cross product.
    check(data["matched"]["axis"], recorded["matched"]["axis"], 1e-7)
    recorded["matched"]["axis"] = data["matched"]["axis"]
    if not same(data, recorded):
        raise ValueError("Directed first payment changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
