"""Which fresh phase readings can depend on a link after one strict repair?"""

from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from math import prod
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event, WORK
from ..receipts import same
from . import remaining_pair, second_meeting
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")


def reach(root, adj):
    seen = {root}
    todo = [root]
    for x in todo:
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def tracks(graph, c, d):
    """Lift every post-first change to the location of a marked single."""
    live = remaining_pair.component(graph, c, d)
    adj, faces = remaining_pair.layout(graph)
    pairs = graph[0].pair.tolist()
    successors, predecessors = defaultdict(set), defaultdict(set)
    moves = defaultdict(set)
    releases = set()
    for x in live:
        for y in second_meeting.successors(adj, faces, x, 1):
            assert y in live
            old, new = x[0] + x[1], y[0] + y[1]
            if old == new:
                changed = {
                    k for k, (a, b) in enumerate(zip(x[2], y[2], strict=True)) if a != b
                }
                (f,) = [
                    f for f, face in enumerate(faces) if changed == {k for k, _ in face}
                ]
                releases.add(f)
            for h in range(20):
                if h in old:
                    continue
                dest = h
                if h in new:
                    dest = old[new.index(h)]
                    k = adj[h][dest][0]
                    assert x[2][k] != y[2][k]
                    moves[x, h].add((k, x[2][k] != 0))
                assert dest not in new
                successors[x, h].add((y, dest))
                predecessors[y, dest].add((x, h))
    assert len(successors) == len(live) * 18
    if (c, d) == (3, 10):
        (visit,) = [x for x in live if x[0] == (6,)]
        assert visit[1] == (10,) and visit[3] == 3
        # At this point the single at 0 must go back to 6 on the next change.
        ((back, h),) = successors[visit, 0]
        assert back[:2] == ((0,), (10,)) and h == 6
    pending = set(successors)
    classes = []
    occupied = set()
    while pending:
        root = next(iter(pending))
        group = reach(root, successors)
        assert group == reach(root, predecessors) and group <= pending
        pending -= group
        sites = sorted({h for _, h in group})
        edges = {k for item in group for k, _ in moves[item]}
        live_edges = {k for item in group for k, written in moves[item] if written}
        assert edges == live_edges and edges.isdisjoint(occupied)
        occupied.update(edges)
        assert (
            len(sites) in (1, 2, 3, 5)
            and len(edges) == {1: 0, 2: 1, 3: 2, 5: 5}[len(sites)]
        )
        if len(sites) == 5:
            (f,) = releases
            assert edges == {k for k, _ in faces[f]}
        assert len(group) == len(live) * (4 if len(sites) == 5 else 1)
        classes.append(
            dict(
                homes=sites,
                contacts=[pairs[k] for k in sorted(edges)],
                states=len(group),
            )
        )
    assert sum(len(row["homes"]) == 5 for row in classes) == len(releases)
    return sorted(classes, key=lambda row: row["homes"])


def census(graph):
    adj, _ = remaining_pair.layout(graph)
    dist = second_meeting.distances(adj)
    histogram = Counter()
    rings = []
    main = None
    for c, d in permutations(range(2, 20), 2):
        if second_meeting.threshold(dist, c, d) <= 1:
            continue
        classes = tracks(graph, c, d)
        if (c, d) == (3, 10):
            main = classes
        histogram.update(len(row["homes"]) for row in classes)
        for row in classes:
            if len(row["homes"]) == 5:
                rings.append([c, d, row["homes"]])
    assert main and len(rings) == 16 and histogram == {1: 72, 2: 636, 3: 92, 5: 16}
    return dict(
        classes_by_number_of_homes={str(i): histogram[i] for i in sorted(histogram)},
        rings=rings,
        classes_3_10=main,
    )


def preparation(graph):
    loads = np.ones(20, int)
    loads[[0, 3]] = 0
    loads[[1, 10]] = 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[[3, 4]] += 1
    sim.energy2 = sim.total()
    sim.check()
    return sim


def word(sim):
    def load(i, j, bit):
        return event(sim, (i, j), bit)

    def pay(i, j):
        return event(sim, tuple(sorted((i, j))), int(i > j), "reserve")

    return [
        load(0, 1, 0),
        law.Opportunity("face", 0, 0),
        load(3, 4, 1),
        load(3, 4, 0),
        pay(4, 3),
        pay(0, 1),
        pay(1, 2),
        load(2, 3, 0),
        load(1, 2, 0),
        load(0, 1, 0),
        pay(1, 0),
        pay(0, 4),
        load(0, 4, 1),
    ]


def addresses(sim, ops):
    """Merge disjoint local orders, summing proposals avoiding pending homes."""
    homes = [set(sim.actors(op)) for op in ops]
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    weight = {
        "load": Fraction(13, 1200),
        "reserve": Fraction(1, 600),
        "face": Fraction(1, 240),
    }

    @lru_cache(None)
    def probability(todo):
        if not todo:
            return Fraction(1)
        pending = set().union(*(homes[k] for k in todo))
        blocked = set()
        mass = Fraction(0)
        for j, k in enumerate(todo):
            if blocked.isdisjoint(homes[k]):
                mass += weight[ops[k].kind] * probability(todo[:j] + todo[j + 1 :])
            blocked.update(homes[k])
        return mass / touch(sim, pending)

    return float(probability(tuple(range(len(ops)))))


def execute(sim, op, tail=()):
    answers = (0,) * len(sim.actors(op)) + tail
    record, reports = sim.compare(op, Branch(answers))
    assert len(answers) == len(reports)
    expected = {"face": "stable", "reserve": "transferred", "load": "odd"}
    assert record["outcome"] == ("strict" if len(tail) == 4 else expected[op.kind])
    return prod(r["probabilities"][a] for r, a in zip(reports, answers, strict=True))


def replay(start, ops, x, control):
    sim = deepcopy(start)
    weight = (
        execute(sim, ops[0], (2, 2, 4, 4))
        * execute(sim, ops[1])
        * execute(sim, ops[2], (2, x))
    )
    assert sim.electric[ops[3].index] == 1
    # The central factor commutes with each site's filter and port turn.
    # Precompensate it on the lower input (single to 4) or the upper input (vacancy to 3).
    link = np.exp(1j * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3)
    if control == "single":
        sim.hands[3] *= link.conj()
    if control == "vacancy":
        sim.hands[4] *= link
    joint = np.zeros((5, 5))
    for i in range(3):
        # The axial middle turn preserves e0 and the doublet.
        preview = deepcopy(sim)
        _, replies = preview.compare(ops[3], Branch((0, 0, i)))
        assert sum(replies[-1]["probabilities"][1:3]) < 1e-24
        for mid in (0, 3, 4):
            t = deepcopy(sim)
            p = weight * execute(t, ops[3], (i, mid))
            for op in ops[4:-1]:
                p *= execute(t, op, (2, 4) if op.kind == "load" else ())
            assert t.electric[ops[-1].index] == 0
            for j in range(3):
                u = deepcopy(t)
                _, r = u.compare(ops[-1], Branch((0, 0, j)))
                assert [a["home"] for a in r] == [0, 4, 0, 0]
                assert u.cycles[:, 0] @ u.electric in (-3, 3)
                scale = prod(
                    a["probabilities"][k] for a, k in zip(r[:3], (0, 0, j), strict=True)
                )
                joint[mid] += p * scale * np.array(r[-1]["probabilities"])
    return joint


def prediction(sim, ops, x, live):
    """Two five-answer instruments on the displaced single alone."""

    def ready(q):
        prices = q - np.array([0, 1, 1, law.GAMMA, law.GAMMA])
        return np.diag(np.exp((1j - 0.5) * law.BETA * prices))

    def turn(op):
        return law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * np.pi / 6)

    def table(i, j, k):
        return sum(abs(law.basis(j).conj().T @ w @ k @ law.basis(i)) ** 2 for w in WORK)

    link = (
        np.diag(np.exp(1j * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3))
        if live
        else np.eye(5)
    )
    first = table(3, 4, link @ turn(ops[3]) @ ready(3))
    last = table(4, 0, turn(ops[-1]).conj().T @ ready(3.5) @ ready(3) @ ready(3.5))
    joint = first[:, x, None] * last.T
    return joint / joint.sum()


def detector(graph):
    sim = preparation(graph)
    ops = word(sim)
    address = addresses(sim, ops)
    response = []
    coarse = np.eye(5)[[0, 1, 2, 4]]
    coarse[0, 3] = 1
    for x in (0, 3, 4):
        native = replay(sim, ops, x, "native")
        erased = replay(sim, ops, x, "single")
        sign = replay(sim, ops, x, "vacancy")
        np.testing.assert_allclose(native, sign, atol=1e-16, rtol=1e-12)
        np.testing.assert_allclose(
            coarse @ native @ coarse.T,
            coarse @ erased @ coarse.T,
            atol=1e-16,
            rtol=1e-12,
        )
        row = dict(
            tag_at_3=x, match_per_1e27_openings=float(1e27 * address * native.sum())
        )
        for name, joint in (("native", native), ("single_link_removed", erased)):
            table = joint / joint.sum()
            np.testing.assert_allclose(
                table, prediction(sim, ops, x, name == "native"), rtol=1e-12, atol=1e-14
            )
            p = table.sum(axis=0)
            row[name] = dict(joint_4_0=table.tolist(), contrast_at_0=float(p[0] - p[3]))
        response.append(row)
    assert response[0]["native"]["contrast_at_0"] > 0.089
    assert response[0]["single_link_removed"]["contrast_at_0"] < -0.049
    return dict(
        address_per_1e23_openings=1e23 * address,
        questions=[[op.kind, list(sim.actors(op)), op.choice] for op in ops],
        responses=response,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    return dict(**census(graph), control=detector(graph))


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("The ring-local comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
