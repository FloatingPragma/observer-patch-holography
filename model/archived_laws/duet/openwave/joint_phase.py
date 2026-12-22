"""Transport of a two-receiver phase product after a strict comparison."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, WORK, event, pair_branches
from ..receipts import same
from . import strict
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
FLOOR = (1 - law.STRENGTH) / 3
ETA = FLOOR + 2 * sqrt(FLOOR * (FLOOR + law.STRENGTH))
WEIGHT = F(str(law.OFFER_WEIGHTS[0])) / 60
X = strict.X


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def opening(graph, s, r, receiver=5, probe=1):
    sim, op = strict.prepare(graph, (0, 2), 1, None)
    sim.hands[0, 3:] *= 1j * s * r
    sim.hands[1, 3:] *= 1j * r
    sim.load[[6, receiver]] = 1 + probe
    sim.initial = sim.load.copy()
    sim.reserve2[[6, receiver]] = 7
    sim.energy2 = sim.total()
    sim.check()
    return sim, op


def follow(sim, row, answers, home, ray):
    """Update the calibrated response from a + tag. No fine history is read here."""
    reply = next(a for a in answers if a["home"] == home)
    _, vectors = sim.readiness_amplitudes(reply["store_levels"])
    ray = ray * vectors[int(reply["answer"] == "wait")]
    ray /= np.linalg.norm(ray)
    if row["kind"] != "load" or row["outcome"] in ("waiting", "insufficient_reserve"):
        return ray, None
    pair = sim.mesh.pair[row["index"]].tolist()
    axis = pair.index(home)
    assert row["before"]["load"][axis] == 1
    sign = 1 - 2 * axis
    ray = law.pulse(row["port"], sign * row["angle"]) @ ray
    if row["after"]["load"][axis] == 1:
        return ray, None
    # The single crosses in the direction opposite the charged probe.
    receiver = pair[1 - axis]
    link = sign * row["before"]["electric"][0]
    ray *= np.exp(1j * link * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3)
    work, phase = answers[-2:]
    assert (
        work["kind"] == "work"
        and phase["kind"] == "phase"
        and phase["home"] == receiver
    )
    ray = WORK[law.LEVELS.index(work["answer"])] @ ray
    p = abs(law.basis(receiver).conj().T @ ray) ** 2
    x = int(X[phase["answer"]])
    # Only the coarse indicator |x| enters the gain.
    gain = float((p[0] - p[3]) / (p[0] + p[3])) if x else 0.0
    return ray, (receiver, x, gain)


def strict_table(graph):
    """Check every joint phase and work weight against the no-sign and dephased controls."""
    ref, op = opening(graph, 1, 1)
    ops, _ = pair_branches(ref, op)
    weights = np.array([[abs(w[0, 0]) ** 2, abs(w[3, 3]) ** 2] for w in WORK])
    base = np.mean(weights, axis=1)
    slopes = np.sqrt(np.prod(weights, axis=1))
    check(slopes.sum(), ETA)
    one = np.array([1, 0, 0, 1, 0])
    quiet = np.einsum("i,j,k,l->ijkl", base, base, one, one) / 4
    cross = np.einsum("i,j,k,l->ijkl", slopes, slopes, X, X) / 4
    panels = {}
    common = None
    checks = 0
    for s, r in product((1, -1), repeat=2):
        sim, _ = opening(graph, s, r)
        ray = np.kron(sim.hands[0], sim.hands[1])
        table = strict.distribution(ops, [ray])
        native, count, _ = strict.direct(sim, op, table)
        checks += count
        p = float(table.sum())
        check(native, p * (quiet + s * cross))
        check(strict.distribution(ops, [law.STRICT_SIGN @ ray]), p * quiet)
        parts = (np.eye(5) - law.DOUBLET, law.DOUBLET)
        check(
            strict.distribution(
                ops, [np.kron(a, b) @ ray for a, b in product(parts, repeat=2)]
            ),
            p * quiet,
        )
        if common is not None:
            check(p, common)
        else:
            common = p
        panels[s, r] = table.sum(axis=(0, 1)) / p
    plus, minus = [np.mean([panels[s, r] for r in (1, -1)], axis=0) for s in (1, -1)]
    for axis in (0, 1):
        check(plus.sum(axis=axis), minus.sum(axis=axis))
    check(X @ plus @ X, ETA**2)
    check(X @ minus @ X, -(ETA**2))
    return common, [plus, minus, (plus + minus) / 2], checks


def launched(graph, receiver, s, r):
    """One real movement per incoming sign before the strict comparison."""
    target, strict_op = opening(graph, s, r, receiver)
    starts = (4, 7 - receiver)
    loads = target.load.copy()
    loads[list(starts)] = loads[:2]
    loads[:2] = 1
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[[0, 1, 2, 4, 5, 6]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    p = 1.0
    for h, k in enumerate(starts):
        op = event(sim, (h, k), h)
        u = law.pulse(int(sim.mesh.port[op.index]), (2 * h - 1) * pi / 6)
        _, (ready, _) = sim.readiness_amplitudes(sim.store_levels(k))
        ray = (u @ target.hands[h]) / ready
        sim.hands[k] = ray / np.linalg.norm(ray)
        # The new single carries the old spectator, so all its answers
        # can be summed. Check every positive receiving branch.
        ops, result = pair_branches(sim, op)
        psi = np.kron(sim.hands[h], sim.hands[k])
        support = 0.0
        for key, matrix in ops.items():
            if key[:2] != (0, 0):
                continue
            out = (matrix @ psi).reshape(5, 5)
            check(out, np.outer(target.hands[h], target.hands[h].conj() @ out))
            support += np.linalg.norm(out) ** 2
        p *= support
        record, _ = sim.compare(op, Branch((0, 0)))
        assert all(record[key] == val for key, val in result.items())
        check(abs(np.vdot(sim.hands[h], target.hands[h])), 1)
    assert sim.load.tolist() == target.load.tolist()
    assert not sim.electric[strict_op.index]
    assert sim.reserve2[:2].tolist() == [6, 6]
    assert not any(
        sim.electric[event(sim, (i, j), 0).index] for i, j in enumerate((6, receiver))
    )
    check(sim.reserve2[[6, receiver]], [7, 7])
    # Whichever incoming pair fires first, its initial home leaves
    # the pending set. Neither other incoming question touches it.
    pending = {0, 1, 2, 4, 5, 6}
    weight = (
        WEIGHT
        / touch(sim, pending)
        * sum(WEIGHT / touch(sim, pending - {k}) for k in starts)
    )
    return float(p), weight


def transfer(sim, pair, bit, axis):
    """Rows map incoming single tags to fresh ones, retaining both-ready mass."""
    home, destination = pair[axis], pair[1 - axis]
    op = event(sim, pair, bit)
    ops, predicted = pair_branches(sim, op)
    assert predicted["outcome"] == "odd"
    assert (
        predicted["before"]["load"][axis] == predicted["after"]["load"][1 - axis] == 1
    )
    channel = np.zeros((5, 3, 5))
    for j in range(5):
        trial = deepcopy(sim)
        trial.hands[home] = law.basis(home)[:, j]
        psi = np.kron(*(trial.hands[h] for h in pair))
        for key, matrix in ops.items():
            if key[:2] == (0, 0):
                channel[j, key[2], key[3]] += np.linalg.norm(matrix @ psi) ** 2
        for w in range(3):
            draw = Branch((0, 0, w))
            test = deepcopy(trial)
            record, answers = test.compare(op, draw)
            assert answers[-1]["home"] == destination
            mass = np.prod(
                [
                    a["probabilities"][k]
                    for a, k in zip(answers[:3], draw.indices[:3], strict=True)
                ]
            )
            check(mass * np.array(answers[-1]["probabilities"]), channel[j, w])
            if j in (0, 3):
                for tag in (0, 3):
                    if channel[j, w, tag] < 1e-14:
                        continue
                    tape = [*answers[:-1], dict(answers[-1], answer=tag)]
                    _, (_, x, gain) = follow(
                        sim, record, tape, home, law.basis(home)[:, 0]
                    )
                    p = channel[j, w]
                    check(X[j] * gain, (p[0] - p[3]) / (p[0] + p[3]))
                    assert x == X[tag]
    check(channel[0, :, [1, 2, 4]], channel[3, :, [1, 2, 4]])
    check(channel[0], channel[3][:, [3, 1, 2, 0, 4]])
    # Advance a representative transcript. The sign hand can only
    # change within its upper block. It has a single readiness level.
    sim.compare(op, Branch((0, 0)))
    check(np.linalg.norm(sim.hands[home][3:]), 1)
    return channel.sum(axis=1)


def race(sim, receiver, a, b):
    """Sum all interleavings through the last required action at each address."""
    if not (a or b):
        return F(1)
    pending = ({0, 6} if a else set()) | ({1, receiver} if b else set())
    result = F(0)
    if a:
        result += race(sim, receiver, a - 1, b)
    if b:
        result += race(sim, receiver, a, b - 1)
    return WEIGHT / touch(sim, pending) * result


def exits(graph, receiver, probe, ready, tables):
    sim, op = opening(graph, 1, 1, receiver, probe)
    before = sim.energy2
    row, _ = sim.compare(op, Branch((0, 0)))
    assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
    assert row["after"]["load"] == [1, 1]
    price = sim.reserve2.copy()
    live = sim.electric.copy()
    address = WEIGHT / touch(sim, {0, 1, 6, receiver})
    maps = [np.eye(5), np.eye(5)]
    rows = []
    for step in (1, 2):
        for h, k in enumerate((6, receiver)):
            axis = step - 1
            move = (1 + probe) // 2 if step == 1 else (1 - probe) // 2
            maps[h] = maps[h] @ transfer(sim, (h, k), move, axis)
        assert sim.total() == before
        if step == 1:
            assert np.all(sim.reserve2[[0, 1, 6, receiver]] == 6)
            assert np.sum(sim.electric**2) == 3
        else:
            assert np.array_equal(sim.electric, live) and np.array_equal(
                sim.reserve2, price
            )
        matched = [maps[0].T @ p @ maps[1] for p in tables]
        mass = float(matched[0].sum())
        check([m.sum() for m in matched], mass)
        scaled = [m / mass for m in matched]
        for a in (0, 1):
            check(scaled[0].sum(axis=a), scaled[1].sum(axis=a))
        mean = [float(X @ m @ X) for m in scaled]
        gains = [float(v[0] @ X / v[0].sum()) for v in maps]
        check(mean, np.array([1, -1, 0]) * ETA**2 * np.prod(gains))
        check([X @ m.sum(axis=0) for m in scaled], 0)
        check([X @ m.sum(axis=1) for m in scaled], 0)
        probability = float(address * race(sim, receiver, step, step)) * ready * mass
        rows.append(
            dict(
                step=step,
                match=probability,
                signed_per_opening=probability * mean[0],
                gains=gains,
                product=mean,
            )
        )
    return dict(peer=receiver, probe=probe, readings=rows)


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    graph = law.graph()
    ready, tables, checks = strict_table(graph)
    sim, _ = opening(graph, 1, 1)
    release = ready * float(WEIGHT / touch(sim, {0, 1}))
    readings = [exits(graph, k, t, ready, tables) for k, t in product((5, 2), (1, -1))]
    for row in readings:
        if row["probe"] == 1:
            launches = [
                launched(graph, row["peer"], s, r)
                for s, r in product((1, -1), repeat=2)
            ]
            p, address = launches[0]
            for q, weight in launches:
                check(p, q)
                assert address == weight
            row["incoming_match"] = row["readings"][0]["match"] * p * float(address)
    joint = readings[0]["readings"][0]
    assert 0.17 < joint["product"][0] < 0.18
    assert 0.12 < readings[2]["readings"][0]["product"][0] < 0.13
    return dict(
        ready=ready,
        release=release,
        eta=ETA,
        strict_product=ETA**2,
        strict_checks=checks,
        minimum_per_release=joint["signed_per_opening"] / release,
        bound_per_release=ETA**4,
        readings=readings,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("The joint phase comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
