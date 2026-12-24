"""Infer a surface from co-receipts alone. No Fold, mesh, direction or time inputs."""

from collections import defaultdict, Counter
from itertools import combinations


def levels(adj, start):
    depth = dict.fromkeys(start, 0)
    front = set(start)
    while front:
        fresh = {v for u in front for v in adj[u] if v not in depth}
        for v in fresh:
            depth[v] = depth[next(iter(front))] + 1
        front = fresh
    return depth


def cycles(adj, u, v):
    # List both short circuits of the link. Include all competing lengths.
    def extend(path):
        end = path[-1]
        if len(path) >= 5 and u in adj[end]:
            yield path
        if len(path) < 6:
            for w in adj[end]:
                if w not in path:
                    yield from extend(path + (w,))

    return tuple(extend((u, v)))


def assemble(training, held):
    owners = defaultdict(set)
    second = defaultdict(set)
    answers = {}
    for h, (early, later) in training.items():
        for stage, reports in ((owners, early), (second, later)):
            for label, sign in reports:
                if answers.setdefault(label, sign) != sign:
                    raise ValueError("Incompatible reports")
                stage[label].add(h)
    if set(answers) != set(owners):
        raise ValueError("No visible origin")
    adj = {h: set() for h in {*training, held}}
    for ends in owners.values():
        if len(ends) == 1:
            ends.add(held)
        if len(ends) != 2:
            raise ValueError("Unknown origin pair")
        u, v = ends
        adj[u].add(v)
        adj[v].add(u)
    if set(map(len, adj.values())) != {3} or len(levels(adj, [held])) != len(adj):
        raise ValueError("Disconnected or unmatched neighbourhoods")
    predicted = defaultdict(list)
    control = defaultdict(list)
    circuits = Counter()
    for label, ends in owners.items():
        paths = cycles(adj, *ends)
        matches = [p for p in paths if {p[2], p[-1]} - {held} == second[label]]
        if len(matches) != 1:
            raise ValueError(f"{len(matches)} compatible circuits")
        ring = matches[0]
        circuits[frozenset(ring)] += 1
        if held in ring:
            pos = ring.index(held)
            rank = 0 if pos < 2 else min(pos - 1, len(ring) - pos)
        else:
            rank = 2 + levels(adj, ring)[held]
        reading = (label, answers[label])
        predicted[rank].append(reading)
        control[levels(adj, ends)[held]].append(reading)
    topology = check_surface(circuits, adj)

    def pages(table):
        return [sorted(table[d]) for d in sorted(table)]

    return pages(predicted), pages(control), topology


def check_surface(circuits, adj):
    assert all(n == len(ring) for ring, n in circuits.items())
    faces = {h: frozenset(r for r in circuits if h in r) for h in adj}
    assert set(map(len, faces.values())) == {3}
    assert len(set(faces.values())) == len(faces)
    sides = defaultdict(set)
    for h, tri in faces.items():
        for e in combinations(tri, 2):
            sides[frozenset(e)].add(h)
    assert set(map(len, sides.values())) == {2}
    assert {frozenset(pair) for pair in sides.values()} == {
        frozenset((h, k)) for h in adj for k in adj[h]
    }
    for r in circuits:
        # The link must be one cycle, ruling out pinched vertices.
        link = {h: adj[h] & r for h in r}
        assert set(map(len, link.values())) == {2}
        assert len(levels(link, [next(iter(r))])) == len(r)
    v, e, f = len(circuits), len(sides), len(faces)
    assert v - e + f == 2
    return v, e, f


def compare(actual, predicted):
    def index(rows):
        return {tuple(r): k for k, page in enumerate(rows) for r in page}

    left, right = map(index, (actual, predicted))
    assert left.keys() == right.keys()
    return sum(left[r] != right[r] for r in left)


def grade(reports):
    topology = set()
    errors = Counter()
    controls = Counter()
    lengths = Counter()
    for held in range(len(reports)):
        train = {h: reports[h][:2] for h in range(len(reports)) if held != h}
        proposed, baseline, counts = assemble(train, held)
        topology.add(counts)
        expected = reports[held]
        errors[compare(expected, proposed)] += 1
        controls[compare(expected, baseline)] += 1
        lengths[len(expected)] += 1
    assert set(errors) == {0} and set(controls) != {0} and len(topology) == 1

    return topology.pop(), dict(controls), dict(lengths)
