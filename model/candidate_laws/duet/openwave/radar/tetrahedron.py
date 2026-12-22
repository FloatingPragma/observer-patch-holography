"""Read a chiral contact registration from local polarization tables on Duet L0."""

from collections import Counter
from itertools import combinations, pairwise
import json
from math import log10, prod, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch
from ..frames import survey
from . import forced

VERTICES = range(20)
SLOTS = (0, 1, 5)
TRIPLE = sqrt(1 - 3 / 5 - 2 / (5 * sqrt(5)))


def check(x, y):
    np.testing.assert_allclose(x, y, atol=3e-10, rtol=0)


def colourings(edges):
    """All proper edge colours 0,1,5, aligned to the caller's order of endpoint pairs."""
    edges = [tuple(map(int, e)) for e in edges]
    assert len(set(edges)) == len(edges) == 30
    incident = [[] for _ in VERTICES]
    for k, (a, b) in enumerate(edges):
        assert 0 <= a < b < 20
        incident[a].append(k)
        incident[b].append(k)
    assert all(len(row) == 3 for row in incident)
    adjacent = [set(incident[a] + incident[b]) - {k} for k, (a, b) in enumerate(edges)]
    labels = [-1] * 30

    def extend(left):
        if not left:
            yield tuple(labels)
            return
        options = [
            ([s for s in SLOTS if all(labels[j] != s for j in adjacent[i])], i)
            for i in left
        ]
        choices, i = min(options, key=lambda z: len(z[0]))
        for slot in choices:
            labels[i] = slot
            yield from extend(left - {i})
        labels[i] = -1

    return sorted(extend(set(range(30))))


def surface(links):
    """Recover all pentagons. Orient one, then propagate opposite edge directions."""
    cycles = set()

    def walk(path):
        if len(path) == 5:
            if path[0] in links[path[-1]]:
                cycles.add(tuple(path))
            return
        for j in links[path[-1]]:
            if j not in path:
                walk(path + [j])

    for i in VERTICES:
        walk([i])
    assert len(cycles) == 120
    starts = {(p[0], p[1]): [] for p in cycles}
    for p in cycles:
        starts[p[:2]].append(p)
    assert len(starts) == 60 and all(len(v) == 2 for v in starts.values())
    seed = min(cycles)
    pending = [seed]
    faces, successor = set(), {}
    while pending:
        p = pending.pop()
        face = frozenset(p)
        if face in faces:
            continue
        faces.add(face)
        for i, b in enumerate(p):
            a, c = p[i - 1], p[(i + 1) % 5]
            assert (b, a) not in successor
            successor[b, a] = c
            (other,) = [f for f in starts[b, a] if frozenset(f) != face]
            pending.append(other)
    assert len(faces) == 12 and len(successor) == 60
    order = []
    for v in VERTICES:
        x = min(links[v])
        y = successor[v, x]
        z = successor[v, y]
        assert successor[v, z] == x and sorted((x, y, z)) == sorted(links[v])
        order.append([x, y, z])
    return faces, order


def symmetries(order):
    """A directed edge image and orientation determine the complete vertex map."""

    def extend(a, b, sense):
        first = order[0][0]
        p = {0: a, first: b}
        pending = [(0, first), (first, 0)]
        while pending:
            u, v = pending.pop()
            x, y = p[u], p[v]
            for step in (1, 2):
                i = order[u][(order[u].index(v) + step) % 3]
                j = order[x][(order[x].index(y) + sense * step) % 3]
                if i not in p:
                    p[i] = j
                    pending.append((i, u))
                assert p[i] == j
        assert sorted(p.values()) == list(VERTICES)
        return tuple(p[i] for i in VERTICES)

    groups = [{extend(a, b, s) for a in VERTICES for b in order[a]} for s in (1, -1)]
    assert all(len(g) == 60 for g in groups) and not groups[0] & groups[1]
    return groups


def catalogue(edges, faces, order):
    """The inference only needs the location of the four minority signs."""
    all_labels = colourings(edges)
    assert len(set(all_labels)) == 60
    edge_index = {e: i for i, e in enumerate(edges)}
    triples = [[edge_index[tuple(sorted((i, j)))] for j in order[i]] for i in VERTICES]
    sets = Counter()
    for labels in all_labels:
        t = [tuple(SLOTS.index(labels[k]) for k in row) for row in triples]
        assert all(sorted(row) == [0, 1, 2] for row in t)
        even = [int((b - a) % 3 == 1) for a, b, _ in t]
        assert sum(even) in (4, 16)
        small = frozenset(i for i in VERTICES if even[i] == (sum(even) == 4))
        assert all(len(f & small) == 1 for f in faces)
        sets[small] += 1
    assert len(sets) == 10 and set(sets.values()) == {6}
    for tet in sets:
        for i, j in combinations(tet, 2):
            assert j not in order[i] and not set(order[i]) & set(order[j])
            assert any(k in order[h] for k in order[i] for h in order[j])
    return set(sets)


def new_table(home, sign, order, extra=None):
    """The AXES preparation and detector with a new route for the partner."""
    route = {9: (13, 18), 5: (13, 14, 19)}[home]
    table = np.empty((3, 3))
    weights = []
    axes = [None, *order[home][:2]] if home == 5 else sorted(order[home])
    for a, row in enumerate(axes):
        for b, col in enumerate(axes):
            sim = survey.opening(home, sign)
            choices = (
                ([col] * 2 if col is not None else [])
                + ([] if extra is None else [extra])
                + ([row] * 3 if row is not None else [])
            )
            questions = [(home, x, sign, "hold") for x in choices]
            questions += [(x, y, -sign, "move") for x, y in pairwise(route)]
            questions.append((home, route[-1], sign, "cancel"))
            op, word, _, _ = survey.traverse(sim, questions)
            rec, answers = sim.compare(op, Branch([0, 0]))
            assert rec["outcome"] == "strict"
            assert (
                answers[-1]["home"] == route[-1] and answers[-1]["analyser"] == "native"
            )
            table[a, b] = answers[-1]["probabilities"][4]
            weights.append(
                word
                + log10(
                    law.OFFER_WEIGHTS[0]
                    / 60
                    * prod(x["probabilities"][0] for x in answers[:2])
                )
            )
    return 2 * table - 1, weights


def axis(baseline, inserted):
    assert np.linalg.svd(baseline, compute_uv=False)[-1] > 0.026
    generator, c = survey.generator(inserted @ np.linalg.inv(baseline))
    check(c, sqrt(3) / 2)
    return generator


def orient(axes):
    for a, b in combinations(axes, 2):
        check(survey.cosine(a, b), -1 / sqrt(5))
    x = float(-np.trace(axes[0] @ axes[1] @ axes[2]))
    check(abs(x), TRIPLE)
    return x


def forecast(base, a, b, volume):
    c = survey.cosine(a, b)
    generator = c / (1 + c) * (a + b) + volume / (1 - c * c) * (a @ b - b @ a)
    rotation = np.eye(3) + 0.5 * generator + (1 - sqrt(3) / 2) * generator @ generator
    return (1 + rotation @ base) / 2


def read(sign, archive, order, sets):
    observed = {}
    for i in range(5):
        base = survey.contrast(archive[f"base_{i}"])
        observed[i] = orient(
            [axis(base, survey.contrast(archive[f"hold_{i}_{j}"])) for j in order[i]]
        )
    common = np.sign(sum(observed.values()))

    def compatible(tet):
        return all((v * common < 0) == (i in tet) for i, v in observed.items())

    candidates = list(filter(compatible, sets))
    assert len(candidates) == 2
    values = []

    def fresh(i, j=None):
        matrix, weights = new_table(i, sign, order, j)
        values.extend(weights)
        return matrix

    base = fresh(9)
    observed[9] = orient([axis(base, fresh(9, j)) for j in order[9]])
    (tet,) = filter(compatible, candidates)
    base = fresh(5)
    j, k, h = order[5]
    a, b = [axis(base, fresh(5, x)) for x in (j, k)]
    target = common * abs(observed[0]) * (-1 if 5 in tet else 1)
    predicted = forecast(base, a, b, target)
    mirror = forecast(base, a, b, -target)
    actual = fresh(5, h)
    observed[5] = orient([a, b, axis(base, actual)])
    data = (actual + 1) / 2
    check(predicted, data)
    assert compatible(tet)
    assert abs(mirror[1, 0] - data[1, 0]) > 0.12
    return dict(
        signed_volume=observed,
        ambiguous=sorted(sorted(t) for t in candidates),
        tetrahedron=sorted(tet),
        missing_partner=h,
        predicted=predicted.tolist(),
        alternative=mirror.tolist(),
        measured=data.tolist(),
        log10_one_order=[min(values), max(values)],
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    links = forced.verify()["neighbours"]
    edges = [(a, b) for a in VERTICES for b in links[a] if a < b]
    faces, order = surface(links)
    proper, mirror = symmetries(order)
    sets = catalogue(edges, faces, order)
    assert sets == catalogue(edges, faces, [row[::-1] for row in order])
    archive = json.loads(survey.OUT.read_text())
    plus, minus = [read(t, archive[str(t)]["records"], order, sets) for t in (1, -1)]
    assert plus["tetrahedron"] == minus["tetrahedron"]
    for i, v in plus["signed_volume"].items():
        check(v, -minus["signed_volume"][i])
    tet = set(plus["tetrahedron"])

    def orbit(group):
        return {frozenset(p[i] for i in tet) for p in group}

    left, right = orbit(proper), orbit(mirror)
    assert len(left) == len(right) == 5 and not left & right and left | right == sets
    assert all(
        sum(i in t for t in left) == sum(i in t for t in right) == 1 for i in VERTICES
    )
    assert sum({p[i] for i in tet} == tet for p in proper) == 12
    return dict(
        cyclic_order=order,
        colourings=6 * len(sets),
        tetrahedron=sorted(tet),
        rotations=sorted(sorted(t) for t in left),
        reflections=sorted(sorted(t) for t in right),
        double=plus,
        vacancy=minus,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
