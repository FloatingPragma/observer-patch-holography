"""Classify every L0 cancellation at a cut where all twelve faces are stable."""

from collections import Counter
from copy import deepcopy
from itertools import pairwise
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import residue

OUT = Path(__file__).with_suffix(".json")


def moves(route, u, v, neighbours):
    """Split at a blank meeting edge, or insert a spur on a written one."""
    assert len(set(route)) == len(route)
    if u in route and v in route:
        cut = route.index(u)
        assert route[cut + 1] == v
        return [*pairwise(route[: cut + 1]), *pairwise(route[:cut:-1])]
    if u in route:
        route, u, v = route[::-1], v, u
    # Now u lies off the final path. The first traveller goes through v to u.
    if v == route[-1]:
        spare = next(h for h in neighbours[v] if h not in route and h != u)
        return [(v, spare), *pairwise(route + [u]), (spare, v)]
    queue = [[h] for h in route[:-1]]
    seen = set(route + [u])
    for spur in queue:
        if spur[-1] == v:
            i = route.index(spur[0])
            return [*pairwise(route[:i] + spur + [u]), *pairwise(route[:i:-1] + spur)]
        for h in neighbours[spur[-1]]:
            if h not in seen:
                seen.add(h)
                queue.append(spur + [h])
    raise AssertionError("No spur reached the meeting")


def approach(graph, steps, u, v, before, after):
    """Replay an admitted sequence on the native instrument."""
    loads = np.ones(20, int)
    loads[0], loads[13] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(17)
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    sim.hands[0] = (np.eye(5)[0] + np.eye(5)[3]) / np.sqrt(2)
    for h, j in steps:
        a, b = sorted((h, j))
        assert sim.load[h] != 1 and sim.load[j] == 1
        op = event(sim, [a, b], int(sim.load[a] < sim.load[b]))
        row, _ = sim.compare(op, Branch((0, 0)))
        assert row["outcome"] == "odd" and sim.load[h] == 1
    assert np.array_equal(sim.electric, before)
    assert sim.load[u] == 0 and sim.load[v] == 2
    op = event(sim, sorted((u, v)), 0)
    assert sim.load_branch(op.index, 0) == sim.load_branch(op.index, 1)
    row, _ = sim.compare(op, Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    assert np.array_equal(sim.electric, after)
    halves = 1 if before[op.index] == 0 else 3
    assert row["after"]["reserve2"] == [
        r + halves for r in row["before"]["reserve2"][::-1]
    ]
    return sim


def close(sim, j, edges, stable_paths):
    """Check the whole next field and the bill at each possible payee."""
    c = sim.cycles[:, j]
    d = c @ sim.electric
    assert abs(d) == 3
    final = sim.electric - np.sign(d) * c
    assert np.max(abs(sim.cycles.T @ final)) <= 2
    path = residue.path(edges, final)
    assert path in stable_paths
    for slot, h in enumerate(sim.face_homes[j]):
        test = deepcopy(sim)
        op = law.Opportunity("face", j, slot)
        row, _ = test.compare(op, Branch((0,) * 5))
        assert row["outcome"] == "released"
        assert np.array_equal(test.electric, final)
        assert np.array_equal(test.reserve2 - sim.reserve2, 2 * (np.arange(20) == h))
    return path


def near(graph):
    """Move the opening double from 13 to 3. A radial edge can now activate."""
    loads = np.ones(20, int)
    loads[0], loads[3] = 0, 2
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(17)
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    for i, j in ((2, 3), (1, 2)):
        row, _ = sim.compare(event(sim, (i, j), 1), Branch((0, 0)))
        assert row["outcome"] == "odd"
    assert sim.load[1] == 2 and max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert sim.electric[event(sim, (0, 1), 0).index] == 0
    row, _ = sim.compare(event(sim, (0, 1), 0), Branch((0, 0)))
    assert row["outcome"] == "strict"
    assert np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2).tolist() == [0]
    row, _ = sim.compare(law.Opportunity("face", 0, 0), Branch((0,) * 5))
    paid = sum(row["after"]["reserve2"]) - sum(row["before"]["reserve2"])
    assert row["outcome"] == "released" and paid == 2
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    return dict(opening=[0, 3], meeting=[0, 1], face=0, paid=paid // 2)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    stable_paths = residue.verify()["paths"]
    mesh, D, raw = graph = law.graph()
    C = residue.oriented(raw)
    edges = mesh.pair.tolist()
    neighbours = [sorted(a + b - h for a, b in edges if h in (a, b)) for h in range(20)]
    base = residue.current(edges, residue.REFERENCE)
    dist = np.where(D @ D.T < 0, 1, 99)
    np.fill_diagonal(dist, 0)
    for i in range(20):
        dist = np.minimum(dist, dist[:, [i]] + dist[[i], :])

    total = simple = 0
    counts = Counter()
    lengths = Counter()
    cases = []
    supports = {}
    for k, (a, b) in enumerate(edges):
        same = bool(dist[0, a] == dist[0, b])
        for f, u, v in ((1, a, b), (-1, b, a)):
            start = base.copy()
            start[k] -= f
            fields, n = residue.stable(C, start)
            total += n
            for e in fields:
                assert np.array_equal(D @ e, D @ start)
                assert np.max(abs(C.T @ e)) <= 2
                g = e.copy()
                g[k] += f
                work = int(e @ e)
                change = int(g @ g) - work
                assert change == 1 + 2 * e[k] * f
                active = np.flatnonzero(abs(C.T @ g) > 2).tolist()
                assert bool(active) == bool(same and e[k] == 0)
                route = residue.path(edges, g)
                if not active:
                    assert route in stable_paths
                steps = moves(route, u, v, neighbours)
                lengths[str(len(steps))] += 1
                sim = approach(graph, steps, u, v, e, g)
                if e[k] != 0:
                    assert e[k] == -f
                    counts[work, change, 0, same] += 1
                    continue
                simple += 1
                if active:
                    assert sorted((route.index(u), route[::-1].index(v))) == [2, 3]
                    assert active == np.flatnonzero(C[k]).tolist()
                    i, j = active
                    assert set(sim.face_homes[i]) & set(sim.face_homes[j]) == {u, v}
                    ends = {}
                    for face in active:
                        supports[str(face)] = list(sim.face_homes[face])
                        ends[str(face)] = close(sim, face, edges, stable_paths)
                    assert ends[str(i)] != ends[str(j)]
                    cases.append(dict(meeting=[u, v], route=route, final_by_face=ends))
                counts[work, change, int(bool(active)), same] += 1

    assert total == 8623584 and sum(counts.values()) == 270
    assert counts == {
        (4, 1, 0, False): 30,
        (5, 1, 1, True): 12,
        (6, -1, 0, False): 180,
        (6, -1, 0, True): 48,
    }
    assert simple == 42 and len(cases) == len(supports) == 12
    assert len({tuple(r["meeting"]) for r in cases}) == 12
    for r, s in zip(cases[::2], cases[1::2], strict=True):
        assert r["meeting"] == s["meeting"][::-1]
        assert r["final_by_face"].keys() == s["final_by_face"].keys()
        assert (
            list(r["final_by_face"].values()) == list(s["final_by_face"].values())[::-1]
        )
    return dict(
        candidate_count=total,
        stable_count=sum(counts.values()),
        simple_count=simple,
        witness_moves=dict(sorted(lengths.items(), key=lambda item: int(item[0]))),
        trigger_count=len(cases),
        near=near(graph),
        census=[
            dict(before=w, change=d, released=p, same_distance=s, count=n)
            for (w, d, p, s), n in sorted(counts.items())
        ],
        payees=supports,
        triggers=cases,
    )


def verify():
    result = collect()
    if result != json.loads(OUT.read_text()):
        raise ValueError("Census at cancellation changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
