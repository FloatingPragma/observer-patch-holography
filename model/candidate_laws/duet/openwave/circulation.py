"""Signed reserve crossing with matched joint marks and separate local clocks."""

from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def oriented_face(graph):
    mesh, _, cycles = graph
    edges = []
    for edge in np.flatnonzero(cycles[:, 0]):
        a, b = map(int, mesh.pair[edge])
        tail, head = (b, a) if cycles[edge, 0] > 0 else (a, b)
        edges.append((int(edge), tail, head))
    assert sorted(t for _, t, _ in edges) == sorted(h for _, _, h in edges)
    return edges


def settled(graph, surplus, hands):
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    law.reserve2[:] = duet.MINIMUM2 + surplus
    law.hands[:] = hands
    law.energy2 = law.total()
    return law


def matched_edge(graph, surplus, hands, edge, tail, head):
    """Sum the native answers to the first reserve question at either end."""
    joint = tail_ready = raw = variance = 0.0
    signs = int(surplus[tail] > 0) - int(surplus[head] > 0)
    for choice, answers in product((0, 1), product(("ready", "wait"), repeat=2)):
        law = settled(graph, surplus, hands)
        event = duet.Opportunity("reserve", edge, choice)
        a, b = law.actors(event)
        result, reports = law.compare(
            event, recorded_choices=[{"answer": ans} for ans in answers]
        )
        probability = 0.5
        for answer, reply in zip(answers, reports, strict=True):
            assert reply["kind"] == "readiness"
            probability *= reply["probabilities"][int(answer == "wait")]
        ready = answers == ("ready", "ready")
        current = int(surplus[tail] + duet.MINIMUM2 - law.reserve2[tail])
        source = (a, b)[choice]
        expected = int(ready and surplus[source] > 0) * (1 if source == tail else -1)
        assert current == expected
        assert np.all(law.load == 1) and np.all(law.electric == 0)
        assert result["outcome"] in ("waiting", "transferred", "empty_reserve")
        joint += probability * ready
        tail_ready += probability * (answers[(a, b).index(tail)] == "ready")
        raw += probability * current
        variance += probability * (2 * current - ready * signs) ** 2
    np.testing.assert_allclose(2 * raw, joint * signs, atol=1e-12, rtol=0)
    expected_variance = 4 if surplus[tail] > 0 and surplus[head] > 0 else signs**2
    np.testing.assert_allclose(variance, joint * expected_variance, atol=1e-12, rtol=0)
    matched = float(duet.OFFER_WEIGHTS[2] / 30 / touch(law, {tail, head}))
    return dict(
        crossing=[tail, head],
        occupancy=[int(surplus[tail]), int(surplus[head])],
        address_match=matched,
        joint_ready=joint,
        tail_ready=tail_ready,
        raw=raw,
        per_joint_ready=raw / joint,
        per_tail_ready=raw / tail_ready,
        unconditional_raw=matched * raw,
        centered_variance=variance,
    )


def panels(graph, edges):
    _, holder, neighbor = edges[0]
    hands = np.tile(np.eye(5, dtype=complex)[4], (20, 1))
    one = np.zeros(20, int)
    one[holder] = 1
    mixed = hands.copy()
    mixed[neighbor] = [1, 0, 0, 0, 0]
    three = one.copy()
    three[holder] = 2
    three[neighbor] = 1
    coherent = hands.copy()
    for k, home in enumerate(sorted(t for _, t, _ in edges)):
        ray = np.arange(1, 6) + 1j * np.arange(k, k + 5)
        coherent[home] = ray / np.linalg.norm(ray)
    result = {}
    for name, surplus, rays in (
        ("one_upper", one, hands),
        ("one_mixed", one, mixed),
        ("three_upper", three, hands),
        ("three_coherent", three, coherent),
        ("empty", np.zeros(20, int), coherent),
    ):
        rows = [matched_edge(graph, surplus, rays, *edge) for edge in edges]
        sums = {
            key: sum(row[key] for row in rows)
            for key in ("raw", "per_joint_ready", "per_tail_ready")
        }
        assert abs(sums["per_joint_ready"]) < 1e-12
        result[name] = dict(rows=rows, sums=sums)
    assert abs(result["one_upper"]["sums"]["raw"]) < 1e-12
    assert abs(result["one_upper"]["sums"]["per_tail_ready"]) > 0.01
    for name in ("one_mixed", "three_upper", "three_coherent"):
        assert abs(result[name]["sums"]["raw"]) > 1e-4
    return result


def cancelled(graph):
    """One actual strict branch leaving two halves and a stable signed seam."""
    loads = np.ones(20, int)
    loads[0], loads[1] = 0, 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = np.eye(5)[4]
    law.reserve2[:] = duet.MINIMUM2
    law.energy2 = law.total()
    edge = law.mesh.pair.tolist().index([0, 1])
    event = duet.Opportunity("load", edge, 0)
    answers = ["ready", "ready", 3, 3, 4, 4]
    result, reports = law.compare(
        event, recorded_choices=[{"answer": ans} for ans in answers]
    )
    indices = [0, 0, 2, 2, 4, 4]
    probability = float(
        np.prod(
            [
                rep["probabilities"][idx]
                for rep, idx in zip(reports, indices, strict=True)
            ]
        )
    )
    assert probability > 0.1 and result["outcome"] == "strict"
    assert np.all(law.load == 1) and max(abs(law.cycles.T @ law.electric)) == 1
    assert law.electric @ law.electric == 1
    np.testing.assert_allclose(abs(law.hands[:, 4]), 1, atol=1e-12, rtol=0)
    return dict(
        placements=np.flatnonzero(law.reserve2 > duet.MINIMUM2).tolist(),
        probability_given_setting=probability,
        frozen_edge_cost=int(law.electric @ law.electric),
    )


def stopped_clocks(graph, edges, initial):
    """Upper preparations. Count crossings up to each endpoint's first load tick."""
    mesh, _, _ = graph
    placements = list(combinations_with_replacement(range(mesh.n), len(initial)))
    counts = np.array([np.bincount(x, minlength=mesh.n) for x in placements])
    index = {tuple(x): i for i, x in enumerate(counts)}
    start = placements.index(tuple(sorted(initial)))
    p = np.exp(-duet.BETA * (duet.MINIMUM2 / 2 - duet.GAMMA))
    rates = p * np.exp(-duet.BETA * counts / 2)
    L = np.zeros((len(counts), len(counts)))
    directions = [(int(a), int(b)) for a, b in mesh.pair]
    for a, b in directions + [(b, a) for a, b in directions]:
        for x in np.flatnonzero(counts[:, a]):
            new = counts[x].copy()
            new[a] -= 1
            new[b] += 1
            y = index[tuple(new)]
            weight = rates[x, a] * rates[x, b] / 600
            L[x, x] += weight
            L[x, y] -= weight
    np.testing.assert_allclose(L, L.T, atol=1e-12, rtol=0)
    currents = np.stack(
        [
            rates[:, a]
            * rates[:, b]
            / 600
            * ((counts[:, a] > 0).astype(int) - (counts[:, b] > 0).astype(int))
            for _, a, b in edges
        ],
        axis=1,
    )
    np.testing.assert_allclose(currents.sum(axis=1), 0, atol=1e-12, rtol=0)
    np.testing.assert_allclose(currents.sum(axis=0), 0, atol=1e-12, rtol=0)
    by_clock = {}
    for i in sorted({a for _, a, _ in edges}):
        h = duet.OFFER_WEIGHTS[0] / 10 * rates[:, i]
        response = np.linalg.solve(np.diag(h) + L, currents)
        np.testing.assert_allclose(h @ response / sum(h), 0, atol=1e-12, rtol=0)
        by_clock[i] = response[start]
    tail = [float(by_clock[a][k]) for k, (_, a, b) in enumerate(edges)]
    head = [float(by_clock[b][k]) for k, (_, a, b) in enumerate(edges)]
    common = by_clock[edges[0][1]].tolist()
    assert abs(sum(common)) < 1e-12
    return dict(
        initial=list(initial),
        tail=tail,
        head=head,
        common_reference=common,
        tail_sum=sum(tail),
        head_sum=sum(head),
        common_sum=sum(common),
    )


def weights(graph):
    """Check the factor identities used by the arbitrary-hand stationary proof."""
    law = settled(graph, np.zeros(20, int), np.tile(np.eye(5)[4], (20, 1)))
    B = np.diag(np.exp(-duet.BETA * duet.SCORES))
    residual = 0.0
    filters = {}
    for n in (0, 1, 2, 3, 4, 5, 6, 7, 8):
        law.reserve2[0] = duet.MINIMUM2 + n
        Q = law.reserve2[0] / 2
        _, (m, w) = law.readiness_amplitudes(law.store_levels(0))
        M, W = np.diag(m), np.diag(w)
        filters[n] = M
        scalar = np.exp(-duet.BETA * Q) * np.eye(5)
        residual = max(
            residual,
            float(np.max(abs(M @ B @ M.conj().T - scalar))),
            float(np.max(abs(W @ B @ W.conj().T - B + scalar))),
        )
        assert min(w) > 0
        for port in set(map(int, law.mesh.port)):
            U = duet.pulse(port, np.pi / 6)
            residual = max(
                residual, float(np.max(abs(U @ scalar @ U.conj().T - scalar)))
            )
    reverse = 0.0
    for i, j in product(range(1, 9), range(8)):
        A = np.kron(filters[i], filters[j])
        other = np.kron(filters[i - 1], filters[j + 1])
        reverse = max(reverse, float(np.max(abs(A - other))))
    assert max(residual, reverse) < 1e-12
    return dict(local_weight_error=residual, reverse_transfer_operator_error=reverse)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    edges = oriented_face(graph)
    departure = cancelled(graph)
    one = stopped_clocks(graph, edges, [edges[0][1]])
    two = stopped_clocks(graph, edges, departure["placements"])
    assert one["tail_sum"] > 0.0006 and one["head_sum"] < -0.0006
    return dict(
        face=0,
        oriented_edges=[list(edge[1:]) for edge in edges],
        matched=panels(graph, edges),
        post_cancellation=departure,
        single_pulse_clocks=one,
        two_half_clocks=two,
        arbitrary_hand_weights=weights(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Circulation comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
