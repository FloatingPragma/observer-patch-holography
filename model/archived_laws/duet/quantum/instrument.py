"""Finite operator and record audit of Duet's local comparison instrument."""

from copy import deepcopy
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
IDENTITY = np.eye(5, dtype=complex)
I2 = np.eye(25, dtype=complex)
SWAP = I2.reshape(5, 5, 5, 5).transpose(1, 0, 2, 3).reshape(25, 25)
WORK = [
    np.diag(np.sqrt((1 - duet.STRENGTH) / 3 + duet.STRENGTH * (duet.GROUP == k))) for k in duet.LEVELS
]


class Branch:
    """Choose prescribed positive readiness answers, then one positive detector branch."""

    def __init__(self, ready):
        self.ready = tuple(ready)
        self.indices = []

    def choice(self, size, p):
        n = len(self.indices)
        i = self.ready[n] if n < len(self.ready) else int(np.argmax(p))
        assert 0 <= i < size and p[i] > 0
        self.indices.append(i)
        return i


def event(law, pair, choice, kind="load"):
    return duet.Opportunity(kind, law.mesh.pair.tolist().index(list(pair)), choice)


def opening(graph, pair=(0, 1), loads=(1, 1), reserves=(38, 38)):
    incoming = np.ones(graph[0].n, int)
    incoming[list(pair)] = loads
    law = duet.ExponentialRepair(incoming, *graph)
    law.reserve2[list(pair)] = reserves
    law.energy2 = law.total()
    law.check()
    return law


def phase_projectors(home):
    return [np.outer(v, v.conj()) for v in duet.basis(home).T]


def ready_vectors(law, opportunity):
    return [law.readiness_amplitudes(law.store_levels(home))[1] for home in law.actors(opportunity)]


def pair_branches(law, op):
    """Build Kraus matrices keyed by the executable's ordered detector indices."""
    assert op.kind in ("load", "reserve")
    ready = ready_vectors(law, op)
    classical = deepcopy(law).apply(op)
    a, b = law.actors(op)
    readers = []
    gate = I2
    if op.kind == "load" and classical["outcome"] != "insufficient_reserve":
        first, second = classical["before"]["load"], classical["after"]["load"]
        for axis, home in enumerate((a, b)):
            if first[axis] != 1 and second[axis] == 1:
                readers.append((axis, home))
        turn = duet.pulse(int(law.mesh.port[op.index]), (2 * op.choice - 1) * pi / 6)
        gate = np.kron(turn, turn.conj().T)
        if classical["outcome"] == "strict":
            gate = gate @ duet.STRICT_SIGN
        if first[0] != second[0]:
            e = classical["before"]["electric"][0]
            link = np.diag(np.exp(1j * e * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3))
            gate = np.kron(link.conj().T, link) @ SWAP @ gate
    branches = {}
    for x, y in product(range(2), repeat=2):
        filt = np.diag(np.kron(ready[0][x], ready[1][y]))
        if x or y:
            branches[x, y] = filt
            continue
        for works in product(range(3), repeat=len(readers)):
            for phases in product(range(5), repeat=len(readers)):
                local = [IDENTITY, IDENTITY]
                for (axis, home), work, phase in zip(readers, works, phases, strict=True):
                    local[axis] = phase_projectors(home)[phase] @ WORK[work]
                branches[0, 0, *works, *phases] = np.kron(*local) @ gate @ filt
    return branches, classical


def pair_check(law, op):
    branches, classical = pair_branches(law, op)
    effects = {key: k.conj().T @ k for key, k in branches.items()}
    effect = sum(effects.values())
    np.testing.assert_allclose(effect, I2, rtol=0, atol=1e-12)
    expected_ready = ready_vectors(law, op)[0][0]
    np.testing.assert_allclose(
        sum(q for key, q in effects.items() if key[0] == 0),
        np.kron(np.diag(abs(expected_ready) ** 2), IDENTITY),
        rtol=0,
        atol=1e-12,
    )
    a, b = law.actors(op)
    # A coherent product preparation tests executable forward and conditional rays.
    u = np.array([1, 2j, -1, 0.7j, 2], complex)
    v = np.array([1j, -0.7, 2j, 1, -2], complex)
    law.hands[a], law.hands[b] = u / np.linalg.norm(u), v / np.linalg.norm(v)
    psi = np.kron(law.hands[a], law.hands[b])
    probs = [float(np.linalg.norm(k @ psi) ** 2) for k in branches.values()]
    np.testing.assert_allclose(sum(probs), 1, rtol=0, atol=1e-12)
    for mask in product(range(2), repeat=2):
        active = deepcopy(law)
        draw = Branch(mask)
        seen, readings = active.compare(op, draw)
        if any(mask):
            assert seen["before"] == seen["after"] and seen["outcome"] == "waiting"
        else:
            assert all(seen[key] == val for key, val in classical.items())
        key = tuple(draw.indices)
        chance = np.prod([r["probabilities"][j] for r, j in zip(readings, key, strict=True)])
        raw = branches[key] @ psi
        np.testing.assert_allclose(np.linalg.norm(raw) ** 2, chance, rtol=0, atol=1e-12)
        outgoing = np.kron(active.hands[a], active.hands[b])
        np.testing.assert_allclose(abs(np.vdot(outgoing, raw)), np.sqrt(chance), rtol=0, atol=1e-12)
        active.check()
        active.budget_check()
    # A maximally entangled local/reference pair reads E^T/d on the remote side.
    remote = effect.T / 25
    np.testing.assert_allclose(remote, I2 / 25, rtol=0, atol=1e-12)
    kept = sum(q for key, q in effects.items() if key[:2] == (0, 0)).T
    selected = kept / np.trace(kept)
    change = float(np.max(abs(selected - remote)))
    assert change > 1e-5
    return effects, classical, change


def fair_table(graph):
    rows = []
    for a, b, choice in product(range(3), range(3), range(2)):
        law = opening(graph, loads=(a, b), reserves=(38, 42))
        probe = event(law, (0, 1), choice)
        effects, row, _ = pair_check(law, probe)
        x, y = row["after"]["load"]
        options = [(u, a + b - u) for u in range(3) if 0 <= a + b - u <= 2]
        assert x + y == a + b and abs(x - y) == min(abs(u - v) for u, v in options)
        assert x - y == (2 * choice - 1) * ((a + b) % 2)
        assert (a - 1) ** 2 + (b - 1) ** 2 - (x - 1) ** 2 - (y - 1) ** 2 == 2 * (abs(a - b) == 2)
        mirror = opening(graph, loads=(b, a), reserves=(42, 38))
        reverse = mirror.apply(event(mirror, (0, 1), 1 - choice))
        assert reverse["after"]["load"] == [y, x]
        assert reverse["after"]["electric"] == [-row["after"]["electric"][0]]
        assert reverse["after"]["reserve2"] == row["after"]["reserve2"][::-1]
        rows.append(
            dict(
                loads=[a, b],
                choice=choice,
                after=[x, y],
                flux=row["after"]["electric"][0],
                branches=len(effects),
            )
        )
    floor = opening(graph, loads=(0, 1), reserves=(6, 6))
    # The selected-setting-only alternative would accept the hold and reject
    # the transfer. The all-branches rule refuses both instead.
    i = event(floor, (0, 1), 0).index
    eligible = [min(floor.load_branch(i, b)[3:]) >= duet.MINIMUM2 for b in (0, 1)]
    assert eligible == [True, False]
    for choice in (0, 1):
        _, row, _ = pair_check(deepcopy(floor), event(floor, (0, 1), choice))
        assert row["outcome"] == "insufficient_reserve"
    return dict(blank_seam=rows, selected_setting_only_control=eligible, active_refuses_both=True)


def face_check(law, face):
    ready = ready_vectors(law, face)
    homes = law.actors(face)
    assert len(homes) == 5
    outcomes = set()
    for payee in range(len(homes)):
        op = duet.Opportunity("face", face.index, payee)
        total = np.zeros(5 ** len(homes))
        for mask in product(range(2), repeat=len(homes)):
            diagonal = np.array([1.0])
            actual = deepcopy(law)
            row, reads = actual.compare(op, Branch(mask))
            outcomes.add(row["outcome"])
            for q, vectors, bit, home in zip(reads, ready, mask, homes, strict=True):
                diagonal = np.kron(diagonal, abs(vectors[bit]) ** 2)
                raw = vectors[bit] * law.hands[home]
                np.testing.assert_allclose(
                    q["probabilities"][bit], np.linalg.norm(raw) ** 2, rtol=0, atol=1e-12
                )
                np.testing.assert_allclose(
                    abs(np.vdot(actual.hands[home], raw)), np.linalg.norm(raw), rtol=0, atol=1e-12
                )
                assert q["answer"] == ("wait" if bit else "ready")
            if row["outcome"] == "released":
                change = np.array(row["after"]["reserve2"]) - row["before"]["reserve2"]
                assert np.flatnonzero(change).tolist() == [payee]
                assert change[payee] == 2 * (
                    np.dot(row["before"]["electric"], row["before"]["electric"])
                    - np.dot(row["after"]["electric"], row["after"]["electric"])
                )
            total += diagonal
            actual.check()
            actual.budget_check()
        np.testing.assert_allclose(total, 1, rtol=0, atol=1e-12)
    return sorted(outcomes)


def released_face(graph):
    law = opening(graph, pair=(0, 13), loads=(0, 2))
    route = [0, 1, 2, 3, 4, 0]
    for src, dst in zip(route, route[1:]):
        op = event(law, sorted((src, dst)), int(src < dst))
        row, _ = law.compare(op, Branch((0, 0)))
        assert row["outcome"] == "odd" and law.load[dst] == 0
    candidates = [i for i in range(law.cycles.shape[1]) if abs(law.cycles[:, i] @ law.electric) == 5]
    assert len(candidates) == 1
    return law, duet.Opportunity("face", candidates[0], 0)


def contexts(graph):
    law = opening(graph, loads=(0, 2), reserves=(7, 8))
    pair = (0, 1)
    load_effects, _, selected = pair_check(deepcopy(law), event(law, pair, 0))
    reserve_effects, _, _ = pair_check(deepcopy(law), event(law, pair, 0, "reserve"))
    x = sum(q for k, q in load_effects.items() if k[0] == 0)
    y = sum(q for k, q in reserve_effects.items() if k[0] == 0)
    either = sum(q for k, q in load_effects.items() if k[:2] == (0, 0))
    wait = load_effects[0, 1]
    np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)
    np.testing.assert_allclose(x, either + wait, atol=1e-12, rtol=0)
    # Squaring and renormalizing probabilities separately in each context
    # fails the same coarse read on an equal two-sector coherent preparation.
    ray = np.kron(
        (IDENTITY[:, 0] + IDENTITY[:, 3]) / np.sqrt(2), (IDENTITY[:, 0] + IDENTITY[:, 3]) / np.sqrt(2)
    )
    source = float(np.vdot(ray, x @ ray).real)
    split = [float(np.vdot(ray, z @ ray).real) for z in (either, wait, I2 - x)]
    coarse_squared = source**2 / (source**2 + (1 - source) ** 2)
    fine_squared = sum(s * s for s in split[:2]) / sum(s * s for s in split)
    assert abs(coarse_squared - fine_squared) > 1e-5
    return dict(
        ready_probability=source,
        ready_suboutcomes=split[:2],
        conditional_remote_control_max_change=selected,
        squared_weight_context_gap=abs(coarse_squared - fine_squared),
    )


def locality(graph):
    def word(source, outside):
        law = opening(graph, pair=(0, 2), loads=(0, 2), reserves=(7, 6))
        law.reserve2.fill(6)
        law.reserve2[:2] = 7
        law.energy2 = law.total()
        law.hands[:] = IDENTITY[:, 3]
        law.hands[0] = (IDENTITY[:, 3] + source * IDENTITY[:, 4]) / np.sqrt(2)
        law.hands[10] = IDENTITY[:, outside]
        rng = np.random.default_rng(224)
        settings = [duet.proposal(rng, law) for _ in range(64)]
        disjoint = event(law, (10, 11), 1)
        _, distant = law.compare(disjoint, Branch((0, 0)))
        first = event(law, (0, 1), 1)
        one, _ = law.compare(first, Branch((0, 0)))
        assert one["outcome"] == "odd"
        last = event(law, (1, 2), 0)
        two, replies = law.compare(last, Branch((0, 0)))
        assert two["outcome"] == "strict" and replies[-1]["home"] == 2
        return settings, distant[0]["probabilities"][0], replies[-1]["probabilities"][4]

    left, outside_a, baseline = word(1, 0)
    right, outside_b, remote = word(1, 3)
    third, _, inside = word(-1, 0)
    assert left == right == third and outside_a != outside_b
    np.testing.assert_allclose(baseline, remote, atol=1e-12, rtol=0)
    assert abs(baseline - inside) > 0.6
    return dict(
        scheduler_draws=64,
        distant_ready=[outside_a, outside_b],
        receiver_p4=[baseline, remote, inside],
        endpoint=2,
        preceding_contacts=[[0, 1], [1, 2]],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    fair = fair_table(graph)
    moves = []
    for qa, qb, choice in product((6, 7), (6, 7), range(2)):
        law = opening(graph, reserves=(qa, qb))
        op = event(law, (0, 1), choice, "reserve")
        _, receipt, _ = pair_check(law, op)
        moves.append(receipt["outcome"])
    face, op = released_face(graph)
    stable = opening(graph)
    # Return through an electric seam made by the actual first swap.
    charged = opening(graph, loads=(0, 1), reserves=(7, 7))
    charged.compare(event(charged, (0, 1), 1), Branch((0, 0)))
    _, reverse, _ = pair_check(charged, event(charged, (0, 1), 0))
    assert reverse["before"]["electric"] == [1] and reverse["after"]["electric"] == [0]
    for pair in ((0, 4), (0, 6)):
        port_case = opening(graph, pair=pair, loads=(0, 2))
        pair_check(port_case, event(port_case, pair, 0))
    return dict(
        fair=fair,
        reserve=moves,
        charged_reverse=reverse,
        face=[face_check(stable, op), face_check(face, op)],
        public_context=contexts(graph),
        locality=locality(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Instrument receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
