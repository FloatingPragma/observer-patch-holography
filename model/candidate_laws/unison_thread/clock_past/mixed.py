"""Finite challenges over early readings, without attaching a position or time."""

import json
import sys
from collections import deque
import numpy as np
from . import order, dimension, find

LIMIT = 75


def panel(info, data, mode):
    readings = data["sign"][:LIMIT]
    events = [(int(t + 1), int(h)) for t, h in zip(*np.nonzero(readings))]
    n = len(events)
    near = np.asarray(info["neighbors"])
    influence = [0] * len(near)
    if mode == "contacts":
        edges, layers = order.earliest(info, data["labels"][:LIMIT])
        appointments = [
            [pair for layer in row for pair in edges[layer].tolist()] for row in layers
        ]
    elif mode != "versions":
        raise ValueError("unknown order")
    rel = np.zeros((n, (n + 7) // 8), np.uint8)
    k = 0
    for t, row in enumerate(readings):
        if mode == "versions":
            old = influence
            influence = [
                old[i] | old[a] | old[b] | old[c] for i, (a, b, c) in enumerate(near)
            ]
        else:
            for a, b in appointments[t]:
                influence[a] = influence[b] = influence[a] | influence[b]
        for i in np.flatnonzero(row):
            rel[k] = np.frombuffer(
                influence[i].to_bytes(rel.shape[1], "little"), np.uint8
            )
            influence[i] |= 1 << k
            k += 1
    return events, np.unpackbits(rel, count=n, axis=1, bitorder="little").T.astype(bool)


def choose(rows, indices, lookup):
    for i in indices:
        rows = find.split(rows, lookup[i])
        if not rows:
            break
    return rows


def select(mask, n, seed, limit, verbose=False):
    """Try n-1 sources, then all extensions via bitset intersections."""
    rng = np.random.default_rng(seed)
    lookup, universe = find.signatures(mask)
    panel = len(mask)
    best = 0
    counts = [0, 0]
    for trial in range(1, limit + 1):
        chosen = rng.integers(panel, size=n - 1).tolist()
        if len(set(chosen)) != len(chosen):
            continue
        keep = universe ^ sum(1 << i for i in chosen)
        rows = choose([keep], chosen, lookup)
        if not rows:
            continue
        counts[0] += 1
        if min(x.bit_count() for x in rows) < 2:
            continue
        counts[1] += 1
        # need both a neighbour and a non-neighbour other than the new
        # source in every cell. First filter can include a self-miss.
        ok = keep
        for k, group in enumerate(sorted(rows, key=int.bit_count)):
            yes = no = 0
            while group and ((yes & no) & ok) != ok:
                i = (group & -group).bit_length() - 1
                group &= group - 1
                y, z = lookup[i]
                yes |= z
                no |= y & ~(1 << i)
            ok &= yes & no
            if not ok:
                break
            if k + 1 > best:
                best = k + 1
                if verbose:
                    print(
                        trial,
                        counts,
                        best,
                        chosen,
                        ok.bit_count(),
                        file=sys.stderr,
                        flush=True,
                    )
        if ok:
            i = (ok & -ok).bit_length() - 1
            chosen.append(i)
            rows = choose([keep ^ (1 << i)], chosen, lookup)
            if len(rows) != 1 << n:
                raise ValueError("incomplete split")
            return dict(
                draw=trial,
                counts=counts,
                ids=chosen + [(x & -x).bit_length() - 1 for x in rows],
            )
    return dict(draw=limit, counts=counts, ids=None)


def check(info, data, mode, points):
    if mode == "contacts":
        chart = order.earliest(info, data["labels"][:LIMIT])
        return dimension.causal(points, chart)
    near = info["neighbors"]
    rel = np.zeros((len(points), len(points)), bool)
    for i, (t, h) in enumerate(points):
        dist = {h: 0}
        q = deque([h])
        while q:
            a = q.popleft()
            for b in near[a]:
                if b not in dist:
                    dist[b] = dist[a] + 1
                    q.append(b)
        for j, (s, b) in enumerate(points):
            rel[i, j] = s > t and s - t >= dist[b]
    return rel


def report(mode, n, limit, verbose=False):
    info, data, _ = order.packet()
    events, rel = panel(info, data, mode)
    seed = 166300 + n
    pick = select(rel | rel.T, n, seed, limit, verbose)
    doc = dict(mode=mode, panel=len(events), n=n, limit=limit, seed=seed, **pick)
    ids = pick["ids"]
    if ids is None:
        return doc
    points = [events[i] for i in ids]
    graph = check(info, data, mode, points)
    np.testing.assert_array_equal(graph, rel[np.ix_(ids, ids)])
    dimension.validate(graph, n)
    doc.update(
        events=[[t, h, int(data["sign"][t - 1, h])] for t, h in points],
        directed=int(graph.sum()),
        chart=dimension.embed(graph, points) if n == 5 else None,
    )
    return doc


if __name__ == "__main__":
    print(
        json.dumps(
            report(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), True), indent=1
        )
    )
