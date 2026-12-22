"""All-single terminal bills after two strict repairs on blank Duet openings."""

from collections import Counter
from itertools import combinations, pairwise, permutations
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event

RECEIPT = Path(__file__).with_suffix(".json")


def edges(graph):
    return {tuple(pair): i for i, pair in enumerate(graph[0].pair.tolist())}


def adjacent(graph):
    pairs = graph[0].pair.tolist()
    return [
        sorted(b if a == h else a for a, b in pairs if h in (a, b))
        for h in range(graph[0].n)
    ]


def paths(neighbors, start, end, cap):
    def visit(prefix):
        if prefix[-1] == end:
            yield prefix
        elif len(prefix) <= cap:
            for dest in neighbors[prefix[-1]]:
                if dest not in prefix:
                    yield from visit((*prefix, dest))

    yield from visit((start,))


def flow(idx, path):
    out = np.zeros(len(idx), int)
    for a, b in pairwise(path):
        out[idx[min(a, b), max(a, b)]] = 1 if a < b else -1
    return out


def short_cycles(graph):
    idx, neighbors = edges(graph), adjacent(graph)
    found = set()
    for a, b in idx:
        for path in paths(neighbors, a, b, 6):
            if len(path) > 2:
                vector = flow(idx, (*path, a))
                found.add(tuple(vector * np.sign(vector[np.flatnonzero(vector)[0]])))
    C = graph[2]
    assert np.all((C * C).sum(axis=0) == 5)
    assert found == {tuple(col * np.sign(col[np.flatnonzero(col)[0]])) for col in C.T}
    return len(found)


def stable(graph, v, d, cap):
    """The finite superset of reachable stable ledgers for this cost cap."""
    assert 2 <= cap <= 9 and len({0, 1, v, d}) == 4
    idx, neighbors = edges(graph), adjacent(graph)
    _, D, C = graph
    rhs = np.zeros(D.shape[0], int)
    rhs[[0, v]], rhs[[1, d]] = 1, -1
    ledgers = set()
    for first, second in permutations((1, d)):
        for left in paths(neighbors, 0, first, cap - 1):
            for right in paths(neighbors, v, second, cap + 1 - len(left)):
                x = flow(idx, left) + flow(idx, right)
                if abs(x).sum() < len(left) + len(right) - 2:
                    continue  # cancellations do not occur in a directed decomposition
                assert np.array_equal(D @ x, rhs)
                if x @ x <= cap and max(abs(C.T @ x)) <= 2:
                    ledgers.add(tuple(x))
    return sorted((np.array(x) for x in ledgers), key=lambda x: (x @ x, tuple(x)))


def arrows(graph, vector):
    return [
        [a, b] if sign > 0 else [b, a]
        for (a, b), sign in zip(graph[0].pair.tolist(), vector, strict=True)
        for _ in range(abs(sign))
    ]


def classify(graph):
    groups = Counter()
    duplicate = []
    for v, d in permutations(range(2, 20), 2):
        bills = tuple(int(x @ x) for x in stable(graph, v, d, 4))
        groups[bills] += 1
        if len(bills) > 1:
            duplicate.append([v, d])
    assert groups == {(): 48, (2,): 54, (3,): 106, (4,): 90, (4, 4): 8}
    return dict(
        short_cycles=short_cycles(graph),
        through_four=[
            dict(bills=list(key), openings=n) for key, n in sorted(groups.items())
        ],
        two_ledgers_at_four=duplicate,
    )


def intervening_releases(graph, v, d):
    """All possible face releases at field cost at most three with one pair left."""
    _, D, C = graph
    initial = np.ones(20, int)
    initial[[0, v]], initial[[1, d]] = 0, 2
    cases = []
    for f, col in enumerate(C.T):
        for ids in combinations(np.flatnonzero(col), 3):
            for sign in (-1, 1):
                x = np.zeros(len(col), int)
                x[list(ids)] = sign * col[list(ids)]
                loads = initial + D @ x
                if list(sorted(loads)) != [0] + [1] * 18 + [2]:
                    continue
                a, b = int(loads.argmin()), int(loads.argmax())
                y = x - sign * col
                assert f == 5 and y @ y == 2
                pair = tuple(sorted((a, b)))
                if pair in edges(graph):
                    assert y[edges(graph)[pair]] == 0
                    exit_pair = [a, b]
                else:
                    assert v == 6 and (a, b) in ((0, 5), (6, 1))
                    exit_pair = [0, 6] if a == 0 else [1, 5]
                    after = y + flow(edges(graph), exit_pair) * (1 if a == 0 else -1)
                    assert np.array_equal(after, flow(edges(graph), (0, 1)))
                cases.append(
                    dict(remaining=[a, b], after=arrows(graph, y), next_pair=exit_pair)
                )
    assert len(cases) == 3
    return cases


def sweep_tree(graph, root=12):
    """Child to parent. Process children before their parents."""
    neighbors = adjacent(graph)
    parent = {root: None}
    queue = [root]
    for h in queue:
        for k in neighbors[h]:
            if k not in parent:
                parent[k] = h
                queue.append(k)
    assert len(queue) == len(neighbors)
    return [[k, parent[k]] for k in queue[:0:-1]]


def witness(graph, v, d, spare, route):
    loads = np.ones(20, int)
    loads[[0, v]], loads[[1, d]] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(law.MINIMUM2)
    for h, n in spare.items():
        sim.reserve2[h] += n
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    ticks = np.zeros(20, int)
    word = []

    def visit(op, expected=None):
        actors = list(sim.actors(op))
        record, answers = sim.compare(op, Branch((0,) * len(actors)))
        assert all(item["answer"] == "ready" for item in answers[: len(actors)])
        ticks[actors] += 1
        if expected is not None:
            assert record["outcome"] == expected, record
            word.append([op.kind, op.index, op.choice, record["outcome"]])
        return record

    def pay(a, b, expected="transferred"):
        return (
            visit(event(sim, tuple(sorted((a, b))), int(a > b), "reserve"), expected)[
                "outcome"
            ]
            == "transferred"
        )

    def move(a, b):
        assert sim.load[a] != 1 and sim.load[b] == 1
        bit = int((a < b) == (sim.load[a] == 0))
        visit(event(sim, tuple(sorted((a, b))), bit), "odd")

    def strict(a, b):
        visit(event(sim, tuple(sorted((a, b))), 0), "strict")

    def face(f, recipient=None, release=False):
        j = 0 if recipient is None else sim.face_homes[f].index(recipient)
        return visit(law.Opportunity("face", f, j), "released" if release else "stable")

    strict(0, 1)
    extra = {}
    if {v, d} == {5, 6}:
        face(5)
        if route == "short":
            pay(5, 15)
            move(6, 15)
            strict(5, 15)
            extra["before_final_face"] = dict(
                cost=int(sim.electric @ sim.electric),
                contrast=int(sim.cycles[:, 5] @ sim.electric),
            )
            assert extra["before_final_face"]["cost"] == 3
            face(5, 6, v == 5)
            assert sim.reserve2[6] == (8 if v == 5 else 6)
            extra["halves_to_16"] = sum(
                pay(6, 16, "transferred" if v == 5 else "empty_reserve")
                for _ in range(2)
            )
        else:
            assert route == "long"
            pay(1, 5)
            pay(0, 6)
            for chain in ((5, 19, 9, 18, 8), (6, 16, 7, 17)):
                for count in range(2, len(chain) + 1):
                    for a, b in pairwise(chain[:count]):
                        pay(a, b)
                for a, b in pairwise(chain):
                    move(a, b)
            strict(8, 17)
    else:
        assert (v, d) == (2, 14)
        face(1)
        face(8)
        if route == "direct":
            move(2, 9)
            move(14, 19)
            strict(9, 19)
        else:
            assert route == "refund"
            move(2, 1)
            move(1, 0)
            assert sim.electric[edges(graph)[0, 1]] == 0
            for chain in ((1, 0, 6), (1, 0), (9, 19, 14, 10), (19, 14, 10, 15)):
                for a, b in pairwise(chain):
                    pay(a, b)
            move(0, 6)
            move(6, 15)
            move(14, 10)
            strict(10, 15)

    assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) <= 2
    x = sim.electric.copy()
    cost = int(x @ x)
    assert any(np.array_equal(x, y) for y in stable(graph, v, d, cost))
    # One all-ready comparison per face supplies a cut of stable readouts.
    seen = set()
    for f, ids in enumerate(sim.face_edges):
        rec = visit(law.Opportunity("face", f, 0))
        assert (
            rec["outcome"] == "stable" and rec["before"]["electric"] == x[ids].tolist()
        )
        assert rec["before"]["load"] == [1] * 5
        seen.update(ids)
    assert len(seen) == len(x)

    # The same postselected tree on every branch. Each sender ends on one empty offer.
    def drain(a, b):
        count = 0
        while pay(a, b, None):
            count += 1
        return count

    collected = [drain(a, b) for a, b in sweep_tree(graph)]
    start = int(ticks[11])
    paid = drain(12, 11)
    assert paid == sim.energy2 - 20 * law.MINIMUM2 - 2 * cost
    assert paid + 1 == ticks[11] - start
    assert np.array_equal(x, sim.electric)
    return dict(
        vacancy=v,
        double=d,
        extra_halves=[[h, n] for h, n in spare.items()],
        route=route,
        word=word,
        **extra,
        arrows=arrows(graph, x),
        cost=cost,
        collected=collected,
        ready_ticks_11=[start + 1, int(ticks[11])],
        halves_to_11=paid,
    )


def collect():
    graph = law.graph()
    assert law.MINIMUM2 == 6 and all(prob > 0 for prob in law.OFFER_WEIGHTS)
    assert law.OFFER_WEIGHTS[2] == 0.1 and law.BETA == 1 / 16 and law.GAMMA > 0
    assert all(a >= 0 and b >= 0 for a, b in law.HAND_ENERGIES)
    depth = {12: 0}
    for child, parent in reversed(sweep_tree(graph)):
        depth[child] = depth[parent] + 1
    assert max(depth.values()) == 5 and depth[11] == 1
    results = []
    for v, d in ((5, 6), (6, 5)):
        by_cost = stable(graph, v, d, 9)
        assert [x @ x for x in by_cost] == [2 if v == 5 else 3, 9]
        assert all(max(abs(x)) == 1 for x in by_cost)
        for spare, route in (
            ({5: 1, 6: 1}, "short"),
            ({5: 7, 6: 5}, "short"),
            ({5: 7, 6: 5}, "long"),
        ):
            result = witness(graph, v, d, spare, route)
            assert result["arrows"] == arrows(graph, by_cost[int(route == "long")])
            results.append(result)
    for route in ("direct", "refund"):
        results.append(witness(graph, 2, 14, {2: 1, 14: 1, 9: 1, 19: 1}, route))
    assert [r["halves_to_11"] for r in results] == [6, 16, 2, 4, 14, 2, 4, 2]
    return dict(
        **classify(graph),
        intervening={str(v): intervening_releases(graph, v, 11 - v) for v in (5, 6)},
        max_distance_to_12=max(depth.values()),
        sweep=sweep_tree(graph),
        trials=results,
    )


def verify():
    result = collect()
    assert json.loads(RECEIPT.read_text()) == result
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
