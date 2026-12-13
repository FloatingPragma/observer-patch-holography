"""Integer replay of the first offered 0–4 opening on the full Level 1 graph."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise

import networkx as nx

from ..tie_sphere.study import chart


def shift(pos, neg, i, j, bit):
    """Two masks encode non-colour links carrying +3 and −3 respectively."""
    if i < j:
        if pos & bit:
            return None
        return ((pos if neg & bit else pos | bit), neg & ~bit)
    if neg & bit:
        return None
    return (pos & ~bit, (neg if pos & bit else neg | bit))


def add(bank, key, x, y):
    a, b = bank.get(key, (0, 0))
    bank[key] = (a + x, b + y)


def trajectory(count=18, sign=-1, mounted=False):
    assert sign in (-1, 1)
    graph, order = chart(mounted)
    edges = [(i, j) for _, i, j in order]
    assert nx.girth(graph) == 5 and len(edges) == 105
    slot = {(a, b): k for k, (i, j) in enumerate(edges) for a, b in ((i, j), (j, i))}
    first = min(slot[0, i] for i in graph[0])
    assert edges[first] == (0, 4)
    colours = {48, 52, 56}
    assert 52 in graph[48] and 52 in graph[56]
    trunk = min(nx.all_shortest_paths(graph, 48, 0))
    assert trunk[1] == 44 and not set(trunk[1:]) & colours
    # Frozen 48→52 and 56→52 lines have charge flux −2 and +1.
    # Active links on the trunk initially carry three in its direction.
    pos = neg = 0
    for i, j in pairwise(trunk):
        pos, neg = shift(pos, neg, i, j, 1 << slot[i, j])
    v = {}
    for u, lower in ((0, 4), (4, 0)):
        p, n = (pos, neg) if lower == 0 else shift(pos, neg, 0, 4, 1 << first)
        for c in (0, 4):
            v[u, lower, c, p, n] = (1 if u == 0 else sign, 0)
    power = 1
    distances = nx.single_source_shortest_path_length(graph, 0)

    @cache
    def route(u, lower):
        if lower in graph[u]:
            return (lower, u)
        (mid,) = set(graph[u]) & set(graph[lower])
        assert mid not in colours
        return (lower, mid, u)

    @cache
    def moves(u, lower, c):
        path = route(u, lower)
        if c == -1:
            assert len(path) == 3
            allowed = [(i, path[1], path[1]) for i in (u, lower)]
        else:
            assert len(path) == 2 and c in (u, lower)
            allowed = [(c, j, -1) for j in graph[c] if j not in colours | {u, lower}]
        result = {}
        if c != -1:
            result[slot[u, lower]] = (u, lower, lower if c == u else u, None)
        for i, j, d in allowed:
            result[slot[i, j]] = (
                j if i == u else u,
                j if i == lower else lower,
                d,
                (i, j) if i == lower else None,
            )
        return sorted(result.items())

    def enqueue(queue, key, start, x, y):
        u, lower, c, p, n = key
        for k, (a, b, d, charged) in moves(u, lower, c):
            if k < start:
                continue
            q = (p, n) if charged is None else shift(p, n, *charged, 1 << k)
            if q is None:
                continue
            add(queue[k], (key, (a, b, d, *q)), x, y)
            return
        add(queue[-1], key, x, y)

    for step in range(1, count + 1):
        queue = [{} for _ in range(len(edges) + 1)]
        for key, (x, y) in v.items():
            enqueue(queue, key, first + 1 if step == 1 else 0, x << 105, y << 105)
        for k, bank in enumerate(queue[:-1]):
            for (src, dst), (x, y) in bank.items():
                if x == y == 0:
                    continue
                assert not (x | y) & 1
                a, b = (x + y) // 2, (y - x) // 2
                enqueue(queue, src, k + 1, a, b)
                enqueue(queue, dst, k + 1, -b, a)
            bank.clear()
        common = 0
        for x, y in queue[-1].values():
            common |= x | y
        trim = (common & -common).bit_length() - 1
        v = {key: (x >> trim, y >> trim) for key, (x, y) in queue[-1].items() if x or y}
        power += 105 - trim
        pivot_off = pivot_dist = 0
        total = adj = off = far = distance = corr = remote = out = blocked = 0
        for (u, lower, c, p, n), (x, y) in v.items():
            w = x * x + y * y
            r = min(distances[u], distances[lower]) >= 3
            pivot = c if c >= 0 else route(u, lower)[1]
            pivot_off += w * (pivot not in (0, 4))
            pivot_dist += w * distances[pivot]
            total += w
            adj += w * (c >= 0)
            off += w * int(not {u, lower} & {0, 4})
            far += w * r
            distance += w * (distances[u] + distances[lower])
            for i, j in pairwise(route(u, lower)):
                change = shift(p, n, i, j, 1 << slot[i, j])
                if change is None:
                    out += w
                    blocked += w * r
                    break
                p, n = change
            else:
                a, b = v.get((lower, u, c, p, n), (0, 0))
                corr += x * a + y * b
                remote += (x * a + y * b) * r
        assert total == 1 << (2 * power)
        yield dict(
            total=F(1),
            pivot_off_source=F(pivot_off, total),
            pivot_distance=F(pivot_dist, total),
            adjacent=F(adj, total),
            both_off_source=F(off, total),
            both_at_least_three=F(far, total),
            mean_distance_from_0=F(distance, 2 * total),
            odd=F(total - corr, 2 * total),
            odd_at_least_three=F(far - remote, 2 * total),
            blocked=F(out, total),
            odd_same_budget=F(total - corr - out, 2 * total),
            odd_far_same_budget=F(far - remote - blocked, 2 * total),
        )


if __name__ == "__main__":
    for j, row in enumerate(trajectory(), 1):
        print(j, *(f"{key}={value}" for key, value in row.items()))
