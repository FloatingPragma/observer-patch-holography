"""Remote input reconstruction from four free return-time distributions."""

from copy import deepcopy
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import current, return_time
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ARMS = list(product((0, 1), (0, 5)))
AGES = (10, 28, 54)
HELD = 16


def check(a, b, tol=1e-12):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)


def adj(a):
    return np.vectorize(lambda x: x.real - x.imag * 1j, otypes=[object])(a.T)


def coordinates(a):
    return [
        a[i, j].real if i <= j else a[i, j].imag for i, j in product(range(3), repeat=2)
    ] + [a[3, 3].real]


def prove(sign, turns):
    """Outward interval elimination on the first three survival probabilities."""
    iv = turns[1, 1][0, 0].ctx
    levels = (0, 1, 1, (3 + iv.sqrt(5)) / 2)
    q = iv.exp((levels[-1] - 3) / 16)
    ready = [iv.exp((iv.mpc(0, 1) - 0.5) * ((iv.mpf(3) - g) / 16)) for g in levels]
    waits = [iv.sqrt(1 - iv.exp((g - iv.mpf(3)) / 16)) for g in levels]
    r = np.outer([x.real - 1j * x.imag for x in ready], ready)
    b = r + np.outer(waits, waits)
    w, f, v = [iv.mpf(a) / 500 for a in (170, 160, 26)]
    skip = 1 - (b + (1 - q)) * w - b * ((1 - q) * f)
    axes = turns[1, sign][:3, :3]
    eye = np.eye(4, dtype=object)
    rows = []
    for k, port in ARMS:
        hold = eye.copy()
        hold[:3, :3] = turns[port, sign][:3, :3]
        launch = adj(hold)
        if k:
            launch[:3, :3] = launch[:3, :3] @ axes
        effect = eye.copy()
        for n in range(4):
            if n or not rows:
                rows.append(coordinates(adj(launch) @ effect @ launch))
            rotated = adj(hold) @ effect @ hold
            effect = (effect * (b * f + w) + (rotated - 2 * effect) * r * v) * q / skip
    current.certify_span(rows)
    return np.array([[current.midpoint(x) for x in row] for row in rows])


def next_step(r, t, upper, hold):
    """Effects pulled back through the next ready tick at home 0."""
    w, f, v = 0.34, 0.32, 0.052
    first = np.outer(r.conj(), r)
    b = first + np.outer(t, t)
    denominator = 1 - w * (1 - upper + b) - f * (1 - upper) * b

    def step(e):
        return (
            upper
            * (e * (w + f * b) + v * (hold.conj().T @ e @ hold - 2 * e) * first)
            / denominator
        )

    return step


def launch(graph, sign, ray, k, port, close=False):
    peer = current.PEER[port]
    loads = np.ones(20, int)
    loads[0] += sign
    loads[15 if close else 13] -= sign
    sim = d.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[[0, 1]] = 7
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = ray
    sim.check()
    weight = 1.0

    def ask(op, key):
        nonlocal weight
        row, reports = sim.compare(op, Branch(key))
        weight *= np.prod(
            [r["probabilities"][i] for r, i in zip(reports, key, strict=True)]
        )
        return row

    first = ask(event(sim, [0, 1], int(sign > 0)), [0, 1 - k])
    assert first["before"] == first["after"] and first["outcome"] == (
        "odd" if k else "waiting"
    )
    for dest, bit in ((1, 1), (peer, 0)):
        row = ask(event(sim, [0, dest], bit, "reserve"), [0, 0])
        assert row["outcome"] == "transferred"
    op = event(sim, [0, peer], int(sign < 0))
    row = ask(op, [0, 0, 2, 4])
    assert row["outcome"] == "odd" and sim.load[peer] == 1 + sign
    assert np.all(sim.reserve2 == 6)
    assert abs(sim.hands[0, 4]) > 1 - 1e-12
    weight *= (d.OFFER_WEIGHTS[0] * d.OFFER_WEIGHTS[2] / 3600) ** 2
    weight /= float(touch(sim, {0, 1, peer}) * touch(sim, {0, peer})) ** 2
    assert weight > 0
    return sim, float(weight)


def chart(coords):
    rho = np.zeros((5, 5), complex)
    rho[3, 3] = coords[9]
    for i in range(3):
        rho[i, i] = coords[4 * i]
        for j in range(i + 1, 3):
            rho[i, j] = (coords[3 * i + j] - 1j * coords[3 * j + i]) / 2
            rho[j, i] = rho[i, j].conjugate()
    return rho


def readable(rho):
    block = rho.copy()
    block[3:, :] = 0
    block[:, 3:] = 0
    block[3, 3] = np.trace(rho[3:, 3:])
    return block


def filtered(ray):
    f = np.diag(np.exp((-0.5 + 1j) * (14.5 - 4 * d.SCORES) / 16))
    y = f @ ray
    return readable(np.outer(y, y.conj()) / np.vdot(y, y))


def strict_prediction(rho, sign):
    """Read work tag 0 on 15 when the sign is cancelled just after the launch."""
    turn = d.pulse(0, -sign * pi / 6)
    filt = np.diag(np.exp((-0.5 + 1j) * (3 - d.SCORES) / 16))
    y = filt @ turn
    out = y @ rho @ y.conj().T
    answer = []
    for bit in (0, 1):
        u = d.pulse(5, (2 * bit - 1) * pi / 6)
        ground = (u @ out @ u.conj().T)[0, 0].real / np.trace(out).real
        answer.append(float((1 - d.STRENGTH) / 3 + d.STRENGTH * ground))
    return answer


def strict_check(graph, sign, ray):
    sim, _ = launch(graph, sign, ray, 0, 0, True)
    answers = []
    for bit in (0, 1):
        op = event(sim, [6, 15], bit)
        assert graph[0].port[op.index] == 5
        total = 0.0
        for tag in range(3):
            row, reports = deepcopy(sim).compare(op, Branch([0, 0, tag]))
            assert row["outcome"] == "strict"
            assert reports[3]["kind"] == "work" and reports[3]["home"] == 15
            total += reports[2]["probabilities"][tag] * reports[3]["probabilities"][0]
        answers.append(total)
    return answers


def check_receiver(sim, peer, sign, hold, r, q):
    """Audit both exit and hold maps on the actual contact, for the whole triplet."""
    op = event(sim, [0, peer], int(sign < 0))
    basis = np.kron(np.eye(5)[:, 4:5], np.eye(5)[:, :3])
    branches, row = pair_branches(sim, op)
    assert row["outcome"] == "odd" and row["before"] == row["after"]
    left = (branches[0, 0] @ basis).reshape(5, 5, 3)
    actual = sum(return_time.channel(k[:3]) for k in left)
    check(actual, q * return_time.channel(hold[:3, :3] @ np.diag(r[:3])))
    exit_branches, exit_row = pair_branches(sim, event(sim, [0, peer], int(sign > 0)))
    assert exit_row["after"]["reserve2"] == [7, 7]
    hits = [op @ basis for key, op in exit_branches.items() if key[:2] == (0, 0)]
    check(sum(op.conj().T @ op for op in hits), q * np.diag(abs(r[:3]) ** 2))
    assert np.count_nonzero(sim.electric) == 1 and np.all(sim.reserve2 == 6)
    for edge in range(30):
        if edge == op.index:
            continue
        for bit in (0, 1):
            other = d.Opportunity("load", edge, bit)
            test = deepcopy(sim).apply(other)
            assert test["before"] == test["after"]
            if peer in sim.actors(other):
                assert test["outcome"] == "insufficient_reserve"


def ambiguity(short, sign):
    """One numerical pair invisible at deadlines 1 and 2, visible at 3."""
    first = np.delete(np.array(short), [3, 6, 9, 12], axis=0)
    x = np.linalg.svd(first, full_matrices=True)[2][-1]
    x *= 0.23 / max(abs(np.linalg.eigvalsh(chart(x))))
    if (short[3] @ x) < 0:
        x = -x
    centre = np.diag([0.25] * 4 + [0])
    pair = [centre + bit * chart(x) for bit in (-1, 1)]
    for rho in pair:
        assert np.linalg.eigvalsh(rho[:4, :4]).min() > 0.019
        check(np.trace(rho), 1)
    check(first @ x, 0)
    delta = np.array(short)[[3, 6, 9, 12]] @ (2 * x)
    assert delta.min() > 2e-7
    work = [strict_prediction(rho, sign) for rho in pair]
    assert abs(work[0][0] - work[1][0]) > 0.04
    return dict(
        deadline_three_differences=np.round(delta, 11).tolist(),
        work_at_15=np.round(work, 6).tolist(),
    )


def read(graph, sign, turns):
    ray = np.array([1, 1, 0.5j, 1, 0], complex) / np.sqrt(3.25)
    initial = filtered(ray)
    short, durations, table, sample, held = [], [], [], [], []
    for k, port in ARMS:
        peer = current.PEER[port]
        sim, weight = launch(graph, sign, ray, k, port)
        check(
            [
                float(touch(sim, {0})),
                float(touch(sim, {peer})),
                float(touch(sim, {0, peer})),
            ],
            [11 / 80, 11 / 80, 5 / 24],
        )
        rates, (r, t) = sim.readiness_amplitudes(sim.store_levels(peer))
        q = rates[3]
        hold = d.pulse(port, sign * pi / 6)
        pre = hold.conj().T @ np.linalg.matrix_power(d.pulse(1, sign * pi / 6), k)
        rho = np.outer(sim.hands[peer], sim.hands[peer].conj())
        check(readable(rho), readable(pre @ initial @ pre.conj().T))
        check_receiver(sim, peer, sign, hold, r, q)
        # Independently evolve the launched input forward on all five levels.
        chan = return_time.channel
        b = chan(np.diag(t)) + chan(np.diag(r))
        i = np.eye(25)
        miss = 0.34 * ((1 - q) * i + b) + 0.32 * (1 - q) * b
        one = q * (
            0.34 * i + 0.32 * b + 0.052 * (chan(hold) - 2 * i) @ chan(np.diag(r))
        )
        step = one @ np.linalg.inv(i - miss)
        back = next_step(r, t, q, hold)
        effect = np.eye(5)
        vec = rho.ravel()
        observed = {}
        for n in range(max(AGES) + 1):
            pull = pre.conj().T @ effect @ pre
            mean = np.trace(vec.reshape(5, 5))
            check(mean, np.trace(initial @ pull))
            if (not n and not short) or 1 <= n <= 3:
                short.append(coordinates(pull))
            if n in AGES or n == HELD:
                observed[str(n)] = float(mean.real)
                if n in AGES:
                    table.append(coordinates(pull))
                    durations.append(mean.real)
                else:
                    held.append(coordinates(pull))
            effect = back(effect)
            vec = step @ vec
        sample.append(dict(port=port, turn=k, matched=weight, survival=observed))
    check(prove(sign, turns), short)
    A = np.array([short[0], *table])
    y = np.array([1, *durations])
    inverse = np.linalg.pinv(A)
    values = inverse @ y
    recovered = chart(values)
    check(recovered, initial, 2e-10)
    delayed = np.array(held) @ values
    check(delayed, [row["survival"][str(HELD)] for row in sample], 2e-10)
    actual = strict_check(graph, sign, ray)
    prediction = strict_prediction(recovered, sign)
    check(actual, prediction, 2e-10)
    erased = strict_prediction(np.diag(np.diag(initial)), sign)
    assert max(abs(np.array(actual) - erased)) > 0.015
    return dict(
        sign=sign,
        early_rank=10,
        settings=sample,
        smallest_singular=float(np.linalg.svd(A, compute_uv=False)[-1]),
        held_tick_predictions=delayed.tolist(),
        ambiguity=ambiguity(short, sign),
        work_predicted=prediction,
        work_direct=actual,
        no_coherence=erased,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    turns = current.frame()[0]
    return dict(panels=[read(graph, s, turns) for s in (1, -1)])


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Return time reconstruction changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
