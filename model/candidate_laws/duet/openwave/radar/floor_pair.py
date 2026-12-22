"""Which meetings put both work units into the freely transferable reserve?"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, pairwise, product
import json
from math import comb, factorial, prod

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from .. import outside_work
from ..flight.residue import current

SHORT = (0, 1, 2)
LONG = (0, 4, 3, 2)
REMOTE = (10, 11, 12, 13, 14)
DELIVERY = ((4, 7, 16, 11),) * 2 + ((4, 7, 17, 12), (3, 8, 17, 12))


def census(graph):
    mesh, d, c = graph
    edges = mesh.pair.tolist()
    source = np.zeros(20, int)
    source[0], source[2] = 1, -1
    counts = [0] * 3
    meetings = {}
    tested = 0
    for cost in range(3):
        for indices in combinations(range(30), cost):
            for values in product((-1, 1), repeat=cost):
                tested += 1
                v = np.zeros(30, int)
                v[list(indices)] = values
                q = source - d @ v
                if q @ q != 2:
                    continue
                counts[cost] += 1
                assert np.max(abs(c.T @ v)) <= 2
                if cost:
                    # At least one sign can refund a written edge to a single.
                    assert any(
                        q[b] == 0 and q[a] * d[a, k] == -v[k]
                        for k in indices
                        for a, b in (mesh.pair[k], mesh.pair[k, ::-1])
                    )
                pair = np.flatnonzero(q).tolist()
                if pair not in edges:
                    continue
                k = edges.index(pair)
                assert v[k] == 0 and tuple(pair) not in meetings
                meetings[tuple(pair)] = cost
                v[k] = q[pair[0]]
                assert np.array_equal(d @ v, source)
                arc = SHORT if cost == 1 else LONG
                assert np.array_equal(v, current(edges, arc))
                contrast = c.T @ v
                if cost == 2:
                    assert np.flatnonzero(abs(contrast) > 2).tolist() == [0]
                    assert abs(contrast[0]) == 3
                    v -= np.sign(contrast[0]) * c[:, 0]
                assert np.array_equal(v, current(edges, SHORT))
                assert np.max(abs(c.T @ v)) <= 2
    assert tested == 1801 and counts == [1, 6, 18]
    assert meetings == {(0, 1): 1, (1, 2): 1, (0, 4): 2, (3, 4): 2, (2, 3): 2}
    return counts, len(meetings)


def lower_bound():
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert (
        law.BETA == 1 / 16 and min(a + b * law.GAMMA for a, b in law.HAND_ENERGIES) == 0
    )
    x = Fraction(13, 1200)

    def price(n):
        # Odd truncation of exp(-n/16) is a lower bound.
        return x * sum(Fraction(-n, 16) ** i / factorial(i) for i in range(6))

    m, h = price(7), price(6)
    first = 2 * m / (2 * m + Fraction(12, 600))
    second = m / (m + x + Fraction(6, 600))
    strict = 2 * h / (2 * h + 2 * x)
    p = first * second * strict
    assert p > Fraction(4213, 100000)
    return float(p)


def opening(graph, sign):
    loads = np.ones(20, int)
    loads[0] += sign
    loads[2] -= sign
    x = law.ExponentialRepair(loads, *graph)
    x.reserve2[:] = 6
    x.reserve2[[0, 2, 3, 4]] = 7
    x.hands[:] = np.eye(5)[4]
    x.energy2 = x.total()
    x.check()
    assert x.face_homes[0] == tuple(range(5)) and x.face_homes[3] == REMOTE
    return x


def example(graph, sign, arc, meeting, bit, deliver=False):
    x = opening(graph, sign)
    mass = 1.0
    ticks = [0] * 20

    def ask(op, outcome):
        nonlocal mass
        actors = x.actors(op)
        for h in actors:
            ticks[h] += 1
        singles = {"odd": 1, "strict": 2}.get(outcome, 0)
        draw = Branch([0] * len(actors) + [2] * singles + [4] * singles)
        rec, replies = x.compare(op, draw)
        assert rec["outcome"] == outcome
        mass *= {"reserve": 1 / 600, "load": 13 / 1200, "face": 1 / 240}[op.kind]
        mass *= prod(
            r["probabilities"][i] for r, i in zip(replies, draw.indices, strict=True)
        )
        assert mass > 0
        return rec

    def send(path, kind):
        for a, b in pairwise(path):
            choice = int(a > b)
            if kind == "load":
                assert x.load[a] != 1 and x.load[b] == 1
                choice ^= int(x.load[a] == 0)
            ask(
                event(x, sorted((a, b)), choice, kind),
                "odd" if kind == "load" else "transferred",
            )

    fund = {
        (SHORT, 0): (3, 2, 1),
        (SHORT, 1): (4, 0, 1),
        (LONG, 0): (0, 1, 2),
        (LONG, 1): (),
        (LONG, 2): (2, 1, 0),
    }
    send(fund[arc, meeting], "reserve")
    send(arc[: meeting + 1], "load")
    send(arc[:meeting:-1], "load")
    cost = len(arc) - 2
    assert x.electric @ x.electric == cost
    assert (x.reserve2 - 6).sum() == 4 - 2 * cost
    pair = sorted(arc[meeting : meeting + 2])
    ask(event(x, pair, bit), "strict")
    assert np.all(x.load == 1) and (x.reserve2 - 6).sum() == 6 - 2 * cost
    if cost == 2:
        ask(law.Opportunity("face", 0, 4), "released")
    assert np.array_equal(x.electric, -sign * current(graph[0].pair.tolist(), SHORT))
    assert np.max(abs(graph[2].T @ x.electric)) <= 2
    assert (x.reserve2 - 6).sum() == 4
    if not deliver:
        return mass
    assert (arc, meeting) == (LONG, 1)
    for path in DELIVERY:
        send(path, "reserve")
    mark = ask(law.Opportunity("face", 3, 0), "stable")
    assert mark["before"]["reserve2"] == [6, 8, 8, 6, 6]
    read = [ticks[h] for h in REMOTE]
    at_mark = mass
    # Both receivers can spend twice without a new receipt, but not a third time.
    for a, b in ((11, 10), (12, 13)):
        send((a, b), "reserve")
        send((a, b), "reserve")
        ask(event(x, sorted((a, b)), int(a > b), "reserve"), "empty_reserve")
    return dict(
        incoming=mark["before"]["reserve2"],
        ticks=read,
        through_mark=at_mark,
        through_spending=mass,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    counts, meetings = census(graph)
    examples = [
        example(graph, s, path, k, bit)
        for s, bit, path in product((-1, 1), (0, 1), (SHORT, LONG))
        for k in range(len(path) - 1)
    ]
    witness = example(graph, 1, LONG, 1, 0, True)
    # Reuse the local stationary identities through six spare halves.
    outside_work.filters(law.ExponentialRepair(np.ones(20, int), *graph))
    near = set(range(5))
    for _ in range(2):
        near |= {
            int(j) for pair in graph[0].pair if near.intersection(pair) for j in pair
        }
    assert near.isdisjoint(REMOTE)
    placements = whole = two = fixed = 0
    for occupied in combinations_with_replacement(range(20), 4):
        placements += 1
        if set(occupied).issubset(REMOTE):
            whole += 1
            two += len(set(occupied)) == 2 and occupied.count(occupied[0]) == 2
            fixed += occupied == (11, 11, 12, 12)
    assert (placements, whole, two, fixed) == (comb(23, 4), 70, 10, 1)
    return dict(
        pre_counts=counts,
        meetings=meetings,
        routes=len(examples),
        detour_lower=lower_bound(),
        placements=placements,
        whole_face=whole,
        two_receivers=two,
        eleven_twelve=fixed,
        witness=witness,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
