"""All first questions of an outside listener, including those before cancellation."""

from copy import deepcopy
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ENDS = (0, 6)
TRACE = np.array([1, 0, 0, 0, 1, 0, 0, 0, 1, 1], dtype=float)
PAIR_TRACE = np.kron(TRACE, TRACE)
# Rates in units of 1/600 per proposal.
LOAD, FACE, PAY = np.array(law.OFFER_WEIGHTS) * [20, 50, 10]
assert (LOAD, FACE, PAY) == (13, 12.5, 1)


def opening(graph, phase=1j, charge=1):
    loads = np.ones(20, int)
    loads[0] += charge
    loads[6] -= charge
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = np.array([0, 1, phase, 0, 0]) / np.sqrt(2)
    sim.hands[6] = np.eye(5)[0]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def blocks(ray):
    return np.r_[np.outer(ray[:3], ray[:3].conj()).ravel(), np.vdot(ray[3:], ray[3:])]


def start(graph):
    """Strict outputs on the two preparations. All joint detector answers enter."""
    seeds = np.zeros((100, 2), complex)
    tags = np.zeros((2, 2, 5, 5))
    sim = opening(graph)
    phase_table = {h: [blocks(u) for u in law.basis(h).T] for h in ENDS}
    for bit in (0, 1):
        op = event(sim, ENDS, bit)
        ops, row = pair_branches(sim, op)
        assert row["outcome"] == "strict" and row["after"]["reserve2"] == [7, 7]
        assert row["after"]["load"] == [1, 1]
        alt, reverse = pair_branches(opening(graph, charge=-1), op)
        assert reverse["after"]["electric"][0] == -row["after"]["electric"][0]
        assert all(np.array_equal(mat, alt[key]) for key, mat in ops.items())
        for arm, phase in enumerate((1j, -1j)):
            src = opening(graph, phase)
            psi = np.kron(src.hands[0], src.hands[6])
            for key, mat in ops.items():
                if key[:2] == (0, 0):
                    tags[arm, bit, key[4], key[5]] += np.linalg.norm(mat @ psi) ** 2
    success = float(tags[0, 0].sum())
    np.testing.assert_allclose(tags.sum(axis=(2, 3)), success, rtol=0, atol=1e-13)
    tags /= success
    for arm in (0, 1):
        for i, j in product(range(5), repeat=2):
            seeds[:, arm] += tags[arm, :, i, j].mean() * np.kron(
                phase_table[0][i], phase_table[6][j]
            )
    np.testing.assert_allclose(PAIR_TRACE @ seeds, 1, atol=1e-13, rtol=0)
    return seeds, success, tags


@lru_cache(maxsize=None)
def turn(port, sign):
    u = law.pulse(port, sign * np.pi / 6)
    assert np.max(abs(u[:3, 3:])) < 1e-12
    out = np.eye(10, dtype=complex)
    out[:9, :9] = np.kron(u[:3, :3], u[:3, :3].conj())
    return out


def filters(sim):
    ready, both, probs = [], [], []
    for n in range(3):
        sim.reserve2[0] = 6 + n
        p, checks = sim.readiness_amplitudes(sim.store_levels(0))
        probs.append(p)
        r, w = [blocks(a) for a in checks]
        # The two upper scores coincide. Keep a single upper population.
        for a in (r, w):
            a[-1] /= 2
        ready.append(r)
        both.append(r + w)
    sim.reserve2[0] = 6
    return np.array(ready), np.array(both), np.array(probs)


def kernel(sim, receiver, all_reserves=False):
    """First-question kernel, dropping identity terms only."""
    ready, full, p = filters(sim)
    placements = list(
        combinations_with_replacement([i for i in range(20) if i != receiver], 2)
    )
    n = len(placements)
    index = {pair: k for k, pair in enumerate(placements)}
    counts = np.array([np.bincount(pair, minlength=20) for pair in placements])
    rate = float(600 * touch(sim, {receiver}))
    assert n == 190 and rate == 82.5
    edges = [tuple(map(int, e)) for e in sim.mesh.pair]
    active = set(ENDS)

    def mask(actors, accepted):
        parts = ready if accepted else full
        left, right = [
            parts[counts[:, a]] if a in actors else np.ones((n, 10)) for a in ENDS
        ]
        result = (left[:, :, None] * right[:, None, :]).reshape(n, 100)
        if accepted:
            for a in set(actors) - active:
                result *= p[counts[:, a], 4, None]
        return result

    turns = []
    moves = []
    diag = np.zeros((n, 100), complex)
    hazard = 0.0
    for face in sim.face_homes:
        if receiver not in face and active.intersection(face):
            diag += FACE * mask(face, False)
            hazard += FACE
    for i, pair in enumerate(edges):
        if receiver in pair:
            continue
        hits = active.intersection(pair)
        gate = mask(pair, True)
        if hits:
            hazard += LOAD + 2 * PAY
            diag += (LOAD + 2 * PAY) * mask(pair, False)
            port = int(sim.mesh.port[i])
            unit = np.eye(10)
            avg = (
                sum(
                    np.kron(
                        *(
                            turn(port, s if pair[0] == h else -s) if h in pair else unit
                            for h in ENDS
                        )
                    )
                    for s in (1, -1)
                )
                / 2
            )
            turns.append((avg - np.eye(100), LOAD * gate))
        for a, b in (pair, pair[::-1]):
            src = np.flatnonzero(counts[:, a])
            dst = [index[tuple(sorted((sum(placements[k]) - a, b)))] for k in src]
            moves.append((src, dst, PAY * gate[src]))
            diag[src] -= PAY * gate[src]
    # Passive reserve transfers have at most two donors and three
    # neighbours each. Pad the six slots with identity mass.
    slots = len(moves) - 2 * len(turns) if all_reserves else 6
    diag += slots * PAY
    hazard += slots * PAY
    total = rate + hazard
    assert total < 600

    def advance(x):
        y = diag[:, :, None] * x
        for mat, weight in turns:
            branches = weight[:, :, None] * x
            lifted = mat @ branches.transpose(1, 0, 2).reshape(100, -1)
            y += lifted.reshape(100, n, -1).transpose(1, 0, 2)
        for src, dst, weight in moves:
            y[dst] += weight[:, :, None] * x[src]
        return y / total

    return index, counts, p, ready, rate / total, advance


def signed_check(sim, receiver, seeds, earlier):
    """Keep even the passive empty offers. Propagate only the difference."""
    index, counts, p, _, stop, advance = kernel(sim, receiver, all_reserves=True)
    delta = np.zeros((len(index), 100, 1), complex)
    delta[index[ENDS], :, 0] = seeds[:, 0] - seeds[:, 1]
    # Diagonal effect on the compressed pair. Evaluate the entire second
    # question, including the ground baseline, with no split by payment.
    g, m = p[0, :2]
    effect = np.tile(g * PAIR_TRACE, (len(index), 1))
    for i, pair in enumerate(sim.mesh.pair):
        if receiver not in pair:
            continue
        peer = int(sum(pair) - receiver)
        assert peer != 0
        levels = counts[:, peer]
        chance = p[levels, 4, None] * PAIR_TRACE
        if peer == 6:
            for k in (0, 1, 2):
                v = np.r_[np.diag(p[k, :3]).ravel(), p[k, 4]]
                chance[levels == k] = np.kron(TRACE, v)
        u = law.pulse(int(sim.mesh.port[i]), np.pi / 6)
        load = LOAD * (m - g) * (1 - abs(u[0, 0]) ** 2)
        payment = PAY * (levels > 0) * (p[1, 0] - g)
        effect += g / 82.5 * (load + payment)[:, None] * chance
    value = 0.0
    terms = 45
    for _ in range(terms):
        value += earlier * stop * np.sum(effect * delta[:, :, 0]).real
        delta = advance(delta)
    # Both omitted tails have the same mass. A ready bit lies in [0,1].
    return dict(
        terms=terms, contrast=float(value), tail=float(earlier * (1 - stop) ** terms)
    )


def listener(graph, seeds, success, receiver):
    sim = opening(graph)
    assert receiver not in ENDS
    sim.hands[receiver] = np.eye(5)[0]
    index, counts, p, ready, stop, advance = kernel(sim, receiver)
    rate = 600 * float(touch(sim, {receiver}))
    earlier = LOAD * success / (rate + LOAD * success)
    g, m, d = p[0, [0, 1, 4]]
    assert abs(success - g * m) < 1e-12
    x = np.zeros((len(index), *seeds.shape), complex)
    x[index[ENDS]] = seeds
    total = np.zeros_like(x)
    tail = 1.0
    steps = 0
    while tail > 1e-16:
        total += stop * x
        x = advance(x)
        tail *= 1 - stop
        steps += 1
    assert np.max(abs(PAIR_TRACE @ x.sum(axis=0) - tail)) < 1e-25
    assert np.max(abs(PAIR_TRACE @ total.sum(axis=0) - 1)) < 1e-12
    # Terminal observation sums. The first load can change the score,
    # the first reserve receipt changes only the price.
    joint = np.zeros(2)
    paid = np.zeros(2)
    direct = np.zeros(2)
    pre = 0.0
    contributions = []
    for i, edge in enumerate(sim.mesh.pair):
        if receiver not in edge:
            continue
        peer = int(sum(edge) - receiver)
        port = int(sim.mesh.port[i])
        mix = np.mean(
            [
                np.linalg.norm(law.pulse(port, s * np.pi / 6)[1:3, 0]) ** 2
                for s in (1, -1)
            ]
        )
        levels = counts[:, peer]
        if peer not in ENDS:
            effect = p[levels, 4, None] * PAIR_TRACE
            # Before release only two singles can turn.
            pre += LOAD / rate * g * (m - g) * mix * d
        else:
            effect = np.stack(
                [
                    np.kron(*(TRACE * ready[k] if a == peer else TRACE for a in ENDS))
                    for k in levels
                ]
            )
        expectation = np.einsum("ij,ijk->ik", effect, total)
        assert np.max(abs(expectation.imag)) < 1e-12
        admission = expectation.real.sum(axis=0)
        receipts = PAY / rate * g * expectation.real[levels > 0].sum(axis=0)
        gain = LOAD / rate * g * (m - g) * mix * admission
        joint += gain
        paid += receipts
        if peer in ENDS:
            direct += gain
        contributions.append(
            dict(
                peer=peer,
                mix=float(mix),
                admission=admission.tolist(),
                loaded=gain.tolist(),
                paid=receipts.tolist(),
            )
        )
    payment = paid * (p[1, 0] - g)
    post = g + joint + payment
    score = earlier * post + (1 - earlier) * (g + pre)

    def spread(a):
        return float(earlier * (a[0] - a[1]))

    check = (
        signed_check(sim, receiver, seeds, earlier) if receiver in (15, 16) else None
    )
    if check:
        assert abs(check["contrast"] - spread(joint + payment)) < check["tail"] + 1e-14
        assert abs(check["contrast"]) > 100 * check["tail"]
    return dict(
        receiver=receiver,
        release_first=float(earlier),
        steps=steps,
        tail=float(tail),
        check=check,
        unweighted_post=contributions,
        before=float(g + pre),
        after=post.tolist(),
        second=score.tolist(),
        delta_direct=spread(direct),
        delta_other=spread(joint - direct),
        delta_payment=spread(payment),
        delta_total=spread(joint + payment),
        received=(earlier * paid).tolist(),
    )


def matched(graph, success, tags):
    """An observable subset. Keep all waits on 6–16 and stable faces."""
    sim = opening(graph)
    sim.hands[15] = np.eye(5)[0]
    strict = event(sim, ENDS, 0)
    g, m = sim.readiness_amplitudes(sim.store_levels(15))[0][:2]
    assert 1200 * touch(sim, {6, 15}) == 250
    assert 1200 * touch(sim, {15}) == 165
    assert sim.apply(strict)["outcome"] == "strict"
    # Between the two shared records, 0–6 loads and reserve proposals
    # touching 6 but missing 15 end the match. Axial loads preserve scores.
    axial = event(sim, (6, 16), 0)
    q = sim.readiness_amplitudes(sim.store_levels(6))[0]
    u = law.pulse(int(sim.mesh.port[axial.index]), np.pi / 6)
    np.testing.assert_allclose(
        u.conj().T @ np.diag(q) @ u, np.diag(q), atol=1e-13, rtol=0
    )
    assert max(abs(sim.cycles.T @ sim.electric)) == 1
    chance = 26 / 250 * success * 26 / (165 + 26 + 8)
    # Direct detector on 15, with 6 prepared on each receiving ray. Its
    # next ready law is independent of the identity of the next offer.
    second = np.zeros(5)
    for j, bit, a, b in product(range(5), range(2), range(2), range(2)):
        trial = deepcopy(sim)
        trial.hands[6] = law.basis(6)[:, j]
        op = event(trial, (6, 15), bit)
        before = trial.reserve2.copy()
        _, first = trial.compare(op, Branch((a, b)))
        np.testing.assert_array_equal(trial.reserve2, before)
        mass = first[0]["probabilities"][a] * first[1]["probabilities"][b]
        _, later = trial.compare(op, Branch((1, 1)))
        assert later[1]["home"] == 15
        second[j] += mass * later[1]["probabilities"][0] / 2
    measured = tags.mean(axis=1).sum(axis=1) @ second
    # Independent prediction from ground leakage in the source turn.
    mix = (
        np.linalg.norm(law.pulse(int(sim.mesh.port[op.index]), np.pi / 6)[1:3, 0]) ** 2
    )
    turn_port = int(sim.mesh.port[strict.index])
    admitted = []
    for phase in (1j, -1j):
        ray = opening(graph, phase).hands[0]
        leak = np.mean(
            [abs((law.pulse(turn_port, s * np.pi / 6) @ ray)[0]) ** 2 for s in (1, -1)]
        )
        admitted.append((1 - leak) * q[1] + leak * (q[0] + q[4]) / 2)
    predicted = g + g * (m - g) * mix * np.array(admitted)
    np.testing.assert_allclose(measured, predicted, atol=1e-13, rtol=0)
    delta = float(measured[0] - measured[1])
    assert -2.69e-6 < delta < -2.67e-6
    return dict(
        chance=float(chance),
        ready_six=np.array(admitted).tolist(),
        second=measured.tolist(),
        difference=delta,
        per_opening=float(chance * delta),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    seeds, success, tags = start(graph)
    causal = matched(graph, success, tags)
    rows = [listener(graph, seeds, success, r) for r in (15, 16, 5, 13)]
    for row in rows:
        total = row["delta_total"]
        assert abs(total - (row["second"][0] - row["second"][1])) < 1e-14
        assert (
            abs(total - sum(row["delta_" + k] for k in ("direct", "other", "payment")))
            < 1e-16
        )
    active, axial, near, far = rows
    assert (
        active["delta_direct"] < -4.4e-8 and 2.4e-8 < active["delta_payment"] < 2.5e-8
    )
    assert -2.02e-8 < active["delta_total"] < -2.00e-8
    assert abs(axial["delta_direct"]) < 1e-20 and axial["delta_total"] > 2.45e-8
    assert near["delta_direct"] == far["delta_direct"] == 0
    assert 2.7e-10 < near["delta_total"] < 2.8e-10 and abs(far["delta_total"]) < 1e-12
    return dict(matched=causal, rows=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("The second question of an outside listener changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
