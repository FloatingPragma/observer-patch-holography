"""Where can the two signs left after one strict cancellation go at one spare unit?"""

from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..receipts import same
from . import second_meeting

RECEIPT = Path(__file__).with_suffix(".json")


def layout(graph):
    mesh, _, cycles = graph
    adj = [{} for _ in range(20)]
    for k, (i, j) in enumerate(mesh.pair.tolist()):
        adj[i][j], adj[j][i] = (k, 1), (k, -1)
    faces = [[(k, s) for k, s in enumerate(row) if s] for row in cycles.T.tolist()]
    return adj, faces


def follow(start, adj, faces, *, motion_only=False):
    todo, seen = [start], {start}
    for x in todo:
        for y in second_meeting.successors(adj, faces, x, 1):
            assert len(y[0]) > 0, "second cancellation"
            if motion_only and y[:2] == x[:2]:
                continue
            if y not in seen:
                todo.append(y)
                seen.add(y)
    return seen


def component(graph, c, d):
    """All post-first (vacancies, doubles, signed edges, cost) tuples for a trapped opening."""
    adj, faces = layout(graph)
    if c == d or min(c, d) < 2 or max(c, d) >= 20:
        raise ValueError("Use distinct extra homes outside 0 and 1")
    if second_meeting.threshold(second_meeting.distances(adj), c, d) <= 1:
        raise ValueError("Both pairs can cancel")
    start = ((0, c), (1, d), (0,) * 30, 0)
    full = follow(start, adj, faces)
    live = {x for x in full if len(x[0]) == 1}
    # From the strict 0-1 branch, every reachable ledger is attainable by
    # moves and funding alone. Every retained odd edge must be reversible.
    baseline = ((c,), (d,), tuple(int(k == adj[0][1][0]) for k in range(30)), 1)
    assert live == follow(baseline, adj, faces, motion_only=True)
    for x in live:
        for y in second_meeting.successors(adj, faces, x, 1):
            if x[:2] != y[:2]:
                assert x in second_meeting.successors(adj, faces, y, 1)
    return live


def scores(dist, c, d):
    """Direct travel or a refund, usable only if the approach fits before the refund."""
    left, right = dist[c][1], dist[0][d]
    assert dist[c][d] >= 4 and left + right >= 5
    a = [dist[c][h] for h in range(20)]
    b = [dist[h][d] for h in range(20)]
    if left <= 2:
        a = [min(v, left - 1 + dist[0][h]) for h, v in enumerate(a)]
    if right <= 2:
        b = [min(v, right - 1 + dist[h][1]) for h, v in enumerate(b)]
    return a, b


def readers(graph, c, d, x):
    """Check every eligible release and every named payee at a reachable cut."""
    (a,), (b,), e, cost = x
    contrast = graph[2].T @ e
    eligible = np.flatnonzero(abs(contrast) >= 3)
    if not len(eligible):
        return []
    assert cost == 3 and len(eligible) == 1
    f = int(eligible[0])
    initial = np.ones(20, int)
    initial[[0, c]], initial[[1, d]] = 0, 2
    sim = law.LocalRepair(initial, *graph)
    sim.reserve2.fill(law.MINIMUM2)
    sim.energy2 = 20 * law.MINIMUM2 + 10
    sim.load[:] = 1
    sim.load[a], sim.load[b] = 0, 2
    expected = np.asarray(e) - np.sign(contrast[f]) * graph[2][:, f]
    for slot, h in enumerate(sim.face_homes[f]):
        sim.electric[:] = e
        sim.reserve2.fill(law.MINIMUM2)
        sim.check()
        row = sim.apply(law.Opportunity("face", f, slot))
        assert row["outcome"] == "released"
        assert np.array_equal(sim.electric, expected)
        assert sim.reserve2[h] == law.MINIMUM2 + 2
        assert int(expected @ expected) == 2
    return [dict(vacancy=a, double=b, face=f, contrast=int(contrast[f]))]


def inspect(graph, dist, c, d):
    live = component(graph, c, d)
    pairs = {(x[0][0], x[1][0]) for x in live}
    left, right = scores(dist, c, d)
    allowed = {(i, j) for i, j in product(range(20), repeat=2) if left[i] + right[j] <= 2}
    assert pairs == allowed
    overlap = sorted(i for i in range(20) if max(left[i], right[i]) <= 2)
    rho = second_meeting.threshold(dist, c, d) + 2
    assert (not overlap) == (rho == 5)
    lengths = set()
    for a, b in pairs:
        lengths.add(min(dist[a][b], dist[a][0] + 1 + dist[1][b], dist[a][1] + 1 + dist[0][b]))
        if (a, b) == (0, 1):
            assert (c, d) in ((6, 2), (4, 5))
    nearest = min(lengths)
    assert lengths == set(range(nearest, 6))
    assert nearest == (1 if (c, d) in ((6, 2), (4, 5)) else rho - 2)
    releases = []
    adj, faces = layout(graph)
    for x in sorted(live):
        observed = readers(graph, c, d, x)
        transitions = [y for y in second_meeting.successors(adj, faces, x, 1) if y[:2] == x[:2]]
        assert len(observed) == len(transitions)
        for row, y in zip(observed, transitions, strict=True):
            expected = np.asarray(x[2]) - np.sign(row["contrast"]) * graph[2][:, row["face"]]
            assert np.array_equal(y[2], expected) and y[3] == 2
        releases.extend(observed)
    predicted = set()
    for f, face in enumerate(faces):
        sites = {i for i, row in enumerate(adj) for edge in row.values() if edge in face}
        if {0, 1} <= sites and (
            (c in sites and dist[c][1] <= 2) or (d in sites and dist[0][d] <= 2)
        ):
            predicted.add(f)
    assert {r["face"] for r in releases} == predicted
    assert len(predicted) <= 1
    assert sorted(r["contrast"] for r in releases) == ([-3, 3] if predicted else [])
    assert len({(r["vacancy"], r["double"]) for r in releases}) == len(releases)
    assert len(live) == len(pairs) + len(releases)
    return dict(
        c=c,
        d=d,
        ledgers=len(live),
        pairs=len(pairs),
        nearest=nearest,
        common_homes=overlap,
        releases=releases,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    adj, _ = layout(graph)
    dist = second_meeting.distances(adj)
    cases = [
        inspect(graph, dist, c, d)
        for c, d in permutations(range(2, 20), 2)
        if second_meeting.threshold(dist, c, d) > 1
    ]
    by_face = Counter(str(row["releases"][0]["face"]) for row in cases if row["releases"])
    assert len(cases) == 48 and by_face == {"0": 8, "5": 8}
    return dict(
        openings=len(cases),
        post_ledgers=sum(row["ledgers"] for row in cases),
        joint_pairs=sum(row["pairs"] for row in cases),
        overlap=dict(Counter(str(len(row["common_homes"])) for row in cases)),
        separation=dict(Counter(str(row["nearest"]) for row in cases)),
        releases=dict(
            openings=sum(by_face.values()),
            by_face=dict(by_face),
            transitions=sum(len(row["releases"]) for row in cases),
        ),
        cases=cases,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Remaining pair census changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
