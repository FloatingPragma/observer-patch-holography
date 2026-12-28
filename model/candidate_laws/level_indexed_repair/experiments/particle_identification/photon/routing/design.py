"""Find four disjoint physical hexagons and five nonintersecting connecting paths."""

from collections import deque
from functools import cache
from itertools import permutations, product
import json
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import distances, peers

dist = distances(16)
nodes = {2 * h + (d + 1) % 2 for h, d in dist.items()}
adj = {u: peers(u) for u in nodes}
gates = ((0, 1), (1, 2), (0, 1), (1, 2))
edges = [(0, 0, 2, 0), (0, 1, 1, 1), (1, 1, 2, 1), (1, 2, 3, 2), (2, 1, 3, 1)]


def abstract_run(hands, start):
    h = list(hands)
    u = start
    for _ in range(100):
        v = ((u - 1) % 6, (u + 1) % 6, 6 + u)[h[u]]
        h[u] = (h[u] + 1) % 3
        if v >= 6:
            return v - 6
        u = v
    raise AssertionError("uncollected")


@cache
def patterns():
    modes = {}
    for hand in product(range(3), repeat=6):
        exits = tuple(abstract_run(hand, u) for u in range(6))
        for inputs in permutations(range(6), 2):
            x, y = map(exits.__getitem__, inputs)
            if len(set((*inputs, x, y))) == 4:
                modes.setdefault((*inputs, x, y), []).append(hand)
    out = {}
    for (a, b, c, d), cold in modes.items():
        warm = modes.get((a, b, d, c), ())
        pairs = [
            (p, q) for p in cold for q in warm if sum(i != j for i, j in zip(p, q)) == 2
        ]
        if pairs:
            out[a, b, c, d] = min(pairs)
    return out


def faces():
    out = {}
    for u in sorted(nodes):
        if dist[u // 2] > 12:
            continue
        for v in adj[u]:
            p = [u, v]
            while len(p) < 7:
                a, b = p[-2:]
                if b not in nodes:
                    break
                near = adj[b]
                p.append(near[(near.index(a) + 1) % 3])
            if len(p) == 7 and p[-1] == u and len(set(p[:-1])) == 6:
                x = p[:-1]
                k = x.index(min(x))
                out[min(tuple(x[j:] + x[:j]) for j in range(6))] = x[k:] + x[:k]
    return list(out.values())


def distances_from_cell(starts):
    queue = deque((u, 0) for u in starts)
    seen = {u: 0 for u in starts}
    while queue:
        u, d = queue.popleft()
        for v in adj[u]:
            if v in nodes and v not in seen:
                seen[v] = d + 1
                queue.append((v, d + 1))
    return seen


def route(starts, ends, blocked, rng):
    rng.shuffle(starts)
    parents = {u: None for u in starts if u not in blocked}
    q = deque(parents)
    while q:
        u = q.popleft()
        if u in ends:
            path = [u]
            while parents[path[-1]] is not None:
                path.append(parents[path[-1]])
            return path[::-1]
        ns = list(adj[u])
        rng.shuffle(ns)
        for v in ns:
            if v in nodes and v not in blocked and v not in parents:
                parents[v] = u
                q.append(v)


def find():
    rng = random.Random(14)
    fs = faces()
    ds = [distances_from_cell(f) for f in fs]
    eligible = [
        [j for j, g in enumerate(fs) if 4 <= min(ds[i][v] for v in g) <= 13]
        for i in range(len(fs))
    ]
    ports = list(patterns())
    for trial in range(10000):
        ids = [rng.randrange(len(fs))]
        for d in range(3):
            choices = [
                j
                for j in eligible[ids[-1]]
                if all(min(ds[i][v] for v in fs[j]) >= 4 for i in ids)
            ]
            if not choices:
                break
            ids.append(rng.choice(choices))
        if len(ids) != 4:
            continue
        cells = [fs[i] for i in ids]
        outer = [[next(w for w in adj[u] if w not in c) for u in c] for c in cells]
        if len(set().union(*outer)) < 24 or any(
            w not in nodes for row in outer for w in row
        ):
            continue
        fixed = set().union(*cells)
        used = set()
        opts = [ports.copy() for _ in cells]
        wires = []
        for ix in rng.sample(range(len(edges)), len(edges)):
            i, a, j, b = edges[ix]
            k = 2 + gates[i].index(a)
            l = gates[j].index(b)
            starts = {outer[i][p[k]] for p in opts[i]}
            ends = {outer[j][p[l]] for p in opts[j]}
            avoid = (fixed | set().union(*outer) | used) - starts - ends
            path = route(list(starts - used), ends - used, avoid, rng)
            if not path:
                break
            opts[i] = [p for p in opts[i] if outer[i][p[k]] == path[0]]
            opts[j] = [p for p in opts[j] if outer[j][p[l]] == path[-1]]
            used.update(path)
            wires.append(([i, a, j, b], path))
        if len(wires) != 5:
            continue
        selected = [min(o) for o in opts]
        return dict(
            cells=cells,
            ports=selected,
            adjacent=outer,
            wires=wires,
            settingPairs=[patterns()[p] for p in selected],
            attempt=trial + 1,
        )
    raise RuntimeError("no layout")


if __name__ == "__main__":
    result = find()
    target = HERE / "layout.json"
    raw = json.dumps(result, indent=2) + "\n"
    if sys.argv[1:] == ["--record"]:
        target.write_text(raw)
    else:
        assert target.read_text() == raw
    print("found on trial", result["attempt"], result["cells"], result["ports"])
