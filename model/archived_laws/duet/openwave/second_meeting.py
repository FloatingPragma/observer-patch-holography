"""The second cancellation with two opposite pairs and a blank opening on L0."""

from collections import Counter, defaultdict, deque
from itertools import permutations
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def distances(adj):
    """Contact distances after deleting edge 0-1."""
    out = []
    for start in range(20):
        row = {start: 0}
        todo = deque([start])
        while todo:
            i = todo.popleft()
            for j in adj[i]:
                if {i, j} != {0, 1} and j not in row:
                    row[j] = row[i] + 1
                    todo.append(j)
        assert len(row) == 20
        out.append(row)
    return out


def threshold(dist, c, d):
    # Residual directed prices for adding a path to one unit from 0 to 1.
    avoid = dist[c][d]
    reverse = dist[c][1] - 1 + dist[0][d]
    same = dist[c][0] + 3 + dist[1][d]
    rho = min(avoid, reverse)
    assert 1 <= rho <= 5 and same > rho
    return max(0, rho - 2)


def orbits(adj, faces):
    """Two checked graph symmetries. Only support is transported between openings."""
    mirror = [0, 1, 5, 15, 6, 2, 4, 16, 10, 19, 8, 17, 12, 13, 18, 3, 7, 11, 14, 9]
    swap = [1, 0, 4, 3, 2, 6, 5, 9, 8, 7, 10, 14, 13, 12, 11, 15, 19, 18, 17, 16]
    edges = {(i, j) for i, row in enumerate(adj) for j in row}
    boundary = {frozenset((i, j) for i, j in edges if adj[i][j] in face) for face in faces}
    assert len(boundary) == 12 and all(len(face) == 5 for face in boundary)
    for p in (mirror, swap):
        assert sorted(p) == list(range(20))
        assert {(p[i], p[j]) for i, j in edges} == edges
        for face in boundary:
            moved = frozenset((p[i], p[j]) for i, j in face)
            assert moved in boundary or frozenset((j, i) for i, j in moved) in boundary
    seen = set()
    for c, d in permutations(range(2, 20), 2):
        if (c, d) in seen:
            continue
        # The endpoint swap also reverses all signs.
        group = {
            (c, d),
            (mirror[c], mirror[d]),
            (swap[d], swap[c]),
            (mirror[swap[d]], mirror[swap[c]]),
        }
        assert not seen.intersection(group)
        seen.update(group)
        yield (c, d), group
    assert len(seen) == 306


def successors(adj, faces, state, opening):
    """Every ledger change after identifying all redistributions of spare halves."""
    vacancies, doubles, e, cost = state
    ceiling = opening + (4 - 2 * len(vacancies))
    for sign, active, opposite in ((1, vacancies, doubles), (-1, doubles, vacancies)):
        for i in active:
            for j, (edge, direction) in adj[i].items():
                if j in active:
                    continue
                strict = j in opposite
                if strict and sign == -1:  # already visited with vacancy first
                    continue
                gain = sign * direction
                new_cost = cost + 1 + 2 * gain * e[edge]
                if new_cost > ceiling + 2 * strict:
                    continue
                new = e[:edge] + (e[edge] + gain,) + e[edge + 1 :]
                if strict:
                    left = tuple(x for x in active if x != i)
                    right = tuple(y for y in opposite if y != j)
                else:
                    moved = tuple(sorted(j if x == i else x for x in active))
                    left, right = (moved, opposite) if sign == 1 else (opposite, moved)
                yield left, right, new, new_cost
    if cost >= 3:
        for face in faces:
            contrast = sum(e[k] * s for k, s in face)
            if abs(contrast) < 3:
                continue
            step = 1 if contrast > 0 else -1
            new = list(e)
            for k, s in face:
                new[k] -= step * s
            yield vacancies, doubles, tuple(new), cost + 5 - 2 * abs(contrast)


def audit(adj, faces, c, d, opening, expected):
    """Forward closure, then a reverse search for the next strict event from each cut."""
    start = ((0, c), (1, d), (0,) * 30, 0)
    seen, todo = {start}, [start]
    parents = defaultdict(set)
    goals, after_first = set(), set()
    for x in todo:
        for y in successors(adj, faces, x, opening):
            if len(y[0]) < len(x[0]):
                goals.add(x)
                if not y[0]:
                    assert expected
                    continue
                after_first.add(y)
            else:
                parents[y].add(x)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    # Do not reverse a strict event. A path to the first is certified
    # independently of the check from every possible state after it.
    found = {x: 0 for x in goals}
    todo = list(goals)
    for y in todo:
        for x in parents[y]:
            if x not in found:
                found[x] = found[y] + 1
                todo.append(x)
    before = sum(len(x[0]) == 2 for x in seen)
    assert after_first and all((x in found) == (len(x[0]) == 2 or expected) for x in seen)
    return dict(before=before, first_outputs=len(after_first), remaining=len(seen) - before), max(
        found.values()
    ) + 1


def census(graph):
    mesh, _, cycles = graph
    adj = [{} for _ in range(20)]
    for edge, (i, j) in enumerate(mesh.pair.tolist()):
        adj[i][j], adj[j][i] = (edge, 1), (edge, -1)
    faces = [[(i, s) for i, s in enumerate(row) if s] for row in cycles.T.tolist()]
    dist = distances(adj)
    groups = list(orbits(adj, faces))
    thresholds = [[], [], [], []]
    for c, d in permutations(range(2, 20), 2):
        thresholds[threshold(dist, c, d)].append([c, d])
    rows = []
    for opening in range(4):
        counts = Counter()
        longest = 0
        for (c, d), group in groups:
            minimum = threshold(dist, c, d)
            assert all(threshold(dist, a, b) == minimum for a, b in group)
            expected = opening >= minimum
            row, length = audit(adj, faces, c, d, opening, expected)
            for key, value in row.items():
                counts[key] += len(group) * value
            longest = max(longest, length)
            counts["both"] += len(group) * expected
        rows.append(dict(opening=opening, **counts, longest_shortest_path=longest))
    return dict(
        representatives=len(groups),
        counts=rows,
        minimum={str(n): [f"{c},{d}" for c, d in pairs] for n, pairs in enumerate(thresholds)},
    )


def witness(graph, c, d, halves, turn_face=False):
    """A direct comparison at 0 and 1, with both incoming signs traced on their own records."""
    assert 6 in (c, d)
    other = d if c == 6 else c
    loads = np.ones(20, int)
    loads[[0, c]], loads[[1, d]] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(law.MINIMUM2)
    sim.reserve2[6] += halves // 2
    sim.reserve2[other] += halves - halves // 2
    sim.energy2 = sim.total()
    sim.check()
    ticks = np.zeros(20, int)
    orders = []
    chance = 1.0

    def take(op):
        nonlocal chance
        actors = sim.actors(op)
        draw = Branch([0] * len(actors))
        row, reports = sim.compare(op, draw)
        ticks[list(actors)] += 1
        address = law.OFFER_WEIGHTS[0] / 60 if op.kind == "load" else law.OFFER_WEIGHTS[1] / 60
        chance *= address * prod(
            report["probabilities"][k] for report, k in zip(reports, draw.indices, strict=True)
        )
        orders.append(
            dict(
                actors=list(actors),
                outcome=row["outcome"],
                ticks=ticks[list(actors)].tolist(),
                setting=op.choice,
                replies=draw.indices,
                before=row["before"],
                after=row["after"],
            )
        )
        return row["outcome"]

    contact = event(sim, (0, 1), 0)
    assert take(contact) == "strict"
    for i, j in ((6, 0), (other, 1)):
        move = event(sim, (j, i), int(sim.load[i] > 1))
        assert take(move) == "odd" and sim.load[i] == 1 and sim.load[j] != 1
    assert ticks[0] == ticks[1] == 2
    assert sim.electric[contact.index] == 1 and int(sim.electric @ sim.electric) == 3
    contrast = sim.cycles.T @ sim.electric
    if turn_face:
        (face,) = np.flatnonzero(abs(contrast) > 2)
        assert take(law.Opportunity("face", int(face), 0)) == "released"
        assert sim.electric[contact.index] == 0
    last = take(contact)
    if c == 6 and halves < 4 and not turn_face:
        assert last == "insufficient_reserve"
    else:
        assert last == "strict" and np.all(sim.load == 1)
    assert chance > 0
    return dict(
        vacancy=c,
        double=d,
        opening_halves=halves,
        word=orders,
        word_probability=float(chance),
        final_edge=int(sim.electric[contact.index]),
        final_spare_halves=int(sim.reserve2.sum() - 120),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    rows = [
        witness(graph, c, d, n)
        for c, d, n in ((2, 6, 2), (6, 2, 2), (6, 2, 3), (6, 2, 4), (6, 5, 2))
    ]
    rows.append(witness(graph, 6, 5, 2, turn_face=True))
    return dict(**census(graph), witnesses=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Second cancellation changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
