"""Payment reconstruction with many like signs and one optional attendance bit."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import locator as loc
from .refund_probe import ledger, neighbors, routes

RECEIPT = Path(__file__).with_suffix(".json")
CUT = [0, 1, 2, 3, 4]


def bounds(graph, adj):
    mesh, div, faces = graph
    a, b = [np.rint(60 * np.linalg.pinv(m)).astype(int) for m in (div, faces.T)]
    np.testing.assert_array_equal(a @ div + b @ faces.T, 60 * np.eye(30, dtype=int))
    assert abs(a).sum(axis=1).max() == 100 and abs(b).sum(axis=1).max() == 36
    length = 0
    for i, j in mesh.pair.tolist():
        paths = routes(adj, i, {j})
        assert len(paths) == 19
        length = max(length, max(map(len, paths.values())))
    assert length <= 6
    return dict(
        scale=60,
        incidence_bound=100,
        face_bound=36,
        edge_bound=2,
        max_survey_steps=length,
        bank_minimum_halves=305,
    )


def loan(sim, path, n):
    for i, j in zip(path, path[1:]):
        for _ in range(n):
            assert loc.pay(sim, i, j)


def direction(sim, adj, i, j):
    """Higher share to j. Only payments reaching a third party enter the result."""
    loc.transfer(sim, i, j, 1)
    a, b = (j, i) if j == 0 else (i, j)
    receipts = loc.read_count(sim, adj, a, b, 9 if a == 0 else 6)
    moved = receipts != (9 if a == 0 else 5)
    if moved:
        loc.transfer(sim, j, i, 1)
    return receipts, int(moved)


def locate(sim, adj, tree):
    rel = {0: 0}
    counts = []
    for path in tree.values():
        if len(path) < 2:
            continue
        i, j = path[-2:]
        f, high_i = direction(sim, adj, i, j)
        r, high_j = direction(sim, adj, j, i)
        assert high_i + high_j <= 1
        rel[j] = rel[i] - high_i + high_j
        counts.append([i, j, f, r])
    return np.array([rel[i] - min(rel.values()) for i in range(20)]), counts


def scan(sim, adj, tree, pattern):
    readings, costs = [], []
    for i, j in sim.mesh.pair.tolist():
        # End at the higher address j. The bank at 0 is never the last home.
        paths = routes(adj, i, {j})
        p = min((v for k, v in paths.items() if pattern[k] != pattern[j]), key=len)
        route = p[::-1] + [j]
        k = route[0]
        assert all(pattern[h] == pattern[j] for h in route[1:])
        bit = 2 * int(pattern[k]) - 1
        extra = 5 * (len(route) - 1)
        loan(sim, tree[k], extra)
        for a, b in zip(route, route[1:]):
            loc.transfer(sim, a, b, bit)
        n = loc.read_count(sim, adj, i, j, 8)
        assert n in (0, 2, 4, 6, 8)
        readings.append(n)
        costs.append((4 - n) // (-2 * bit))
        for a, b in zip(route[::-1], route[-2::-1]):
            loc.transfer(sim, a, b, bit)
        loan(sim, tree[k][::-1], extra)
    return readings, costs


def attendance(sim, high, low):
    """Check the instrument on this ledger. The choice of incoming rays is immaterial."""
    trial = deepcopy(sim)
    op = event(trial, sorted((high, low)), int(low < high))
    for h in (high, low):
        trial.hands[h] = np.eye(5)[4]
    _, missed = trial.compare(op, Branch((1, 0)))
    assert len(missed) == 2
    row, reports = trial.compare(op, Branch((0, 0)))
    assert row["outcome"] == "odd"
    work = [r["home"] for r in reports if r["kind"] == "work"]
    assert len(work) == 1
    return int(work[0] == high)


def survey(sim, adj):
    released = loc.settle(sim)
    stable = ledger(sim)
    tree = routes(adj, 0, set())
    tape = loc.fund(sim, tree)
    for path in tree.values():
        loan(sim, path, 2)
    funded = ledger(sim)
    pattern, counts = locate(sim, adj, tree)
    assert ledger(sim) == funded
    payments = dict(face_halves=released, tree=counts)
    if not any(pattern):
        assert len(set(sim.load)) == 1 and not sim.electric.any()
        result = dict(payments=payments, constant_alternatives=[-1, 0, 1])
    else:
        assert max(pattern) == 1
        receipts, field = scan(sim, adj, tree, pattern)
        assert ledger(sim) == funded
        payments["terminal"] = receipts
        delta = sim.divergence @ field
        opening = pattern - delta
        assert set(opening) == {0, 1}
        i, j = next((a, b) for a, b, _, _ in counts if pattern[a] != pattern[b])
        high, low = (i, j) if pattern[i] else (j, i)
        bit = attendance(sim, high, low)
        current = pattern + bit - 1
        initial = opening + bit - 1
        # Blind reconstruction ends here. Compare with registers only as an audit.
        np.testing.assert_array_equal(sim.electric, field)
        np.testing.assert_array_equal(sim.load - 1, current)
        np.testing.assert_array_equal(sim.initial - 1, initial)
        result = dict(
            payments=payments,
            recovered_edges=field,
            higher_sites=np.flatnonzero(pattern).tolist(),
            attendance_edge=[high, low],
            work_at_high=bit,
            signed_now=current.tolist(),
            signed_opening=initial.tolist(),
            cut_change=int(delta[CUT].sum()),
            cut_charge=int(current[CUT].sum()),
        )
    for path in reversed(list(tree.values())):
        loan(sim, path[::-1], 2)
    loc.restore(sim, tape)
    assert ledger(sim) == stable
    return result


def prepare(graph, elevated, offset):
    loads = np.full(20, offset, int)
    loads[list(elevated)] += 1
    return d.ExponentialRepair(loads, *graph)


def survey_pair(graph, adj, elevated, moves):
    """Keep both full reports available before compacting the shared payment record."""
    results = []
    for offset in (1, 0):
        sim = prepare(graph, elevated, offset)
        for i, j in moves:
            op = event(sim, sorted((i, j)), int(j < i))
            row, _ = sim.compare(op, Branch((0, 0)))
            assert row["outcome"] == "odd"
        results.append(survey(sim, adj))
    return results


def paired(graph, adj, elevated, moves):
    pos, neg = survey_pair(graph, adj, elevated, moves)
    for field in (
        "payments",
        "higher_sites",
        "recovered_edges",
        "attendance_edge",
        "cut_change",
    ):
        assert pos[field] == neg[field]
    assert [pos["work_at_high"], neg["work_at_high"]] == [1, 0]
    for key in ("signed_opening", "signed_now"):
        np.testing.assert_array_equal(
            np.array(pos[key]) - np.array(neg[key]), np.ones(20)
        )
    return dict(
        positive=pos,
        shifted=dict(
            work_at_high=neg["work_at_high"],
            cut_charge=neg["cut_charge"],
            negative_sites=np.flatnonzero(neg["signed_now"]).tolist(),
        ),
    )


def free_trial(graph, adj):
    sim = prepare(graph, [0, 4, 6], 1)
    seed = 21122026
    rng = np.random.default_rng(seed)
    marks = waits = moves = 0
    while marks < 128:
        op = d.proposal(rng, sim)
        row, reports = sim.compare(op, rng)
        if 0 in sim.actors(op):
            tick = reports[sim.actors(op).index(0)]["answer"] == "ready"
            marks += int(tick)
            waits += int(not tick)
        moves += int(
            row["outcome"] == "odd" and row["before"]["load"] != row["after"]["load"]
        )
        if 0 in sim.actors(op) and tick and marks == 12:
            first_moves = moves
    return dict(
        seed=seed,
        moves_through_mark_12=first_moves,
        ready_at_zero=marks,
        waits_at_zero=waits,
        moves=moves,
        **survey(sim, adj),
    )


TEN_EACH = (
    [2, 9, 18, 0, 3, 4, 6, 7, 8, 10],
    [(2, 1), (1, 5), (5, 15), (9, 2), (2, 1), (18, 9), (9, 19), (19, 5)],
)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    adj = neighbors(graph[0])
    proof = bounds(graph, adj)
    uniform = [survey(prepare(graph, (), fill), adj) for fill in range(3)]
    assert uniform[0] == uniform[1] == uniform[2]
    equal = paired(graph, adj, *TEN_EACH)
    assert max(equal["positive"]["recovered_edges"]) == 2
    circuit = paired(graph, adj, [0, 13], [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)])
    assert circuit["positive"]["payments"]["face_halves"] == [10]
    return dict(
        certificate=proof,
        cut=CUT,
        free=free_trial(graph, adj),
        ten_each=equal,
        two_or_eighteen=circuit,
        uniform=uniform[0],
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Payment scan of like deviations changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
