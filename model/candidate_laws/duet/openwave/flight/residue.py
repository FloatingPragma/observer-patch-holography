"""Certify the final bills for one opposite pair originally at 0 and 13."""

from copy import deepcopy
from itertools import pairwise, product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event

OUT = Path(__file__).with_suffix(".json")
REFERENCE = [0, 1, 2, 9, 18, 13]
DETOUR = [0, 1, 2, 9, 19, 14, 13]


def current(edges, path):
    h = np.zeros(len(edges), dtype=int)
    for i, j in pairwise(path):
        h[edges.index(sorted((i, j)))] += 1 if i < j else -1
    return h


def oriented(C):
    """Choose signs so adjacent face loops traverse their common edge oppositely."""
    C = C.copy()
    assert C.shape == (30, 12) and np.all(abs(C).sum(axis=0) == 5)
    assert np.all(abs(C).sum(axis=1) == 2) and np.max(abs(C)) == 1
    seen = [0]
    for i in seen:
        for j in np.flatnonzero(C.T @ C[:, i]):
            if j not in seen:
                if C[:, i] @ C[:, j] > 0:
                    C[:, j] *= -1
                seen.append(j)
    assert len(seen) == 12 and not C.sum(axis=1).any()
    return C


def stable(C, base):
    Z = C[:, :-1]
    # The proposed inverse is checked over the integers before it is used.
    H = Z.T @ Z
    inv = np.rint(60 * np.linalg.inv(H)).astype(int)
    W = np.column_stack((inv, np.zeros(11, dtype=int)))
    W -= np.sort(W, axis=1)[:, 5, None]
    assert np.max(abs(W)) <= 60
    assert np.array_equal(W @ C.T @ Z, 60 * np.eye(11, dtype=int))
    shift = W @ C.T @ base
    radius = 2 * abs(W).sum(axis=1)
    low, high = -((radius + shift) // 60), (radius - shift) // 60
    assert low.min() >= -3 and high.max() <= 3
    ranges = [range(int(x), int(y) + 1) for x, y in zip(low, high, strict=True)]
    tail = np.array(list(product(*ranges[4:])), dtype=int)
    fields = []
    for head in product(*ranges[:4]):
        x = np.column_stack((np.broadcast_to(head, (len(tail), 4)), tail))
        ok = np.max(abs((C.T @ base) + x @ (Z.T @ C)), axis=1) <= 2
        fields.extend((base + x[ok] @ Z.T).tolist())
    return np.array(fields, dtype=int), prod(map(len, ranges))


def path(edges, vector):
    # Extract an ordered path from the signed field. Reject any additional edges.
    rem = [
        (i, j) if v > 0 else (j, i)
        for (i, j), v in zip(edges, vector, strict=True)
        if v
    ]
    result = [0]
    while rem:
        (nxt,) = [j for i, j in rem if i == result[-1]]
        rem.remove((result[-1], nxt))
        result.append(nxt)
    assert result[-1] == 13 and np.array_equal(current(edges, result), vector)
    return result


def control(graph, edges, paths):
    """Follow an admitted detour, then compare two different paid releases."""
    loads = np.ones(20, int)
    loads[0], loads[13] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(17)
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = (np.eye(5)[0] + np.eye(5)[3]) / np.sqrt(2)
    sim.energy2 = sim.total()
    assert sim.energy2 == 344
    for a, b in pairwise(DETOUR):
        op = event(sim, sorted((a, b)), int(a < b))
        record, _ = sim.compare(op, Branch((0, 0)))
        assert record["outcome"] == ("strict" if b == 13 else "odd")
    assert np.all(sim.load == 1) and np.array_equal(
        sim.electric, current(edges, DETOUR)
    )
    before = int(sim.electric @ sim.electric)
    eligible = np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2)
    releases = []
    for i in eligible.tolist():
        test = deepcopy(sim)
        op = law.Opportunity("face", i, 0)
        record, _ = test.compare(op, Branch((0,) * 5))
        gain = int(test.reserve2.sum() - sim.reserve2.sum())
        assert record["outcome"] == "released" and gain == 2
        assert np.max(abs(test.cycles.T @ test.electric)) == 2
        final = path(edges, test.electric)
        assert final in paths
        releases.append(dict(face=i, recipient=test.actors(op)[0], path=final))
    assert before == 6 and len(releases) == 2
    assert releases[0]["path"][-2] != releases[1]["path"][-2]
    return dict(detour=DETOUR, unsettled_work=before, alternatives=releases)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    mesh, D, raw = graph
    edges = mesh.pair.tolist()
    C = oriented(raw)
    assert D.shape == (20, 30) and not (D @ C).any()
    incidence = np.zeros_like(D)
    for k, (a, b) in enumerate(edges):
        assert a < b
        incidence[a, k], incidence[b, k] = 1, -1
    assert np.array_equal(D, incidence)
    base = current(edges, REFERENCE)
    delta = np.eye(20, dtype=int)[0] - np.eye(20, dtype=int)[13]
    assert np.array_equal(D @ base, delta)
    dist = np.where(D @ D.T < 0, 1, 99)
    np.fill_diagonal(dist, 0)
    for i in range(20):
        dist = np.minimum(dist, dist[:, [i]] + dist[[i], :])
    assert dist.max() == dist[0, 13] == 5
    fields, count = stable(C, base)
    paths = sorted(path(edges, v) for v in fields)
    assert len(paths) == len({tuple(x[:3]) for x in paths}) == 6
    assert np.all(fields @ D.T == delta) and np.max(abs(fields @ C)) == 2
    work = set((fields**2).sum(axis=1).tolist())
    assert work == {5}
    return dict(
        candidate_count=count,
        stable_count=len(paths),
        settled_work=work.pop(),
        paths=paths,
        reserve_halves=20 * 17 + 2 * (2 - 5),
        control=control(graph, edges, paths),
    )


def verify():
    result = collect()
    if result != json.loads(OUT.read_text()):
        raise ValueError("Final field classification changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
