"""Build four successive switches on ordinary reciprocal contacts."""

from dataclasses import replace
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "service.c").exists())
sys.path.insert(0, str(LAW))
from opening import prepare  # noqa: E402

SEEDS = {
    4: [1936, 2033, 2038, 2035, 1940, 1943],
    5: [3786, 3803, 3796, 3819, 3834, 3829],
    202: [1338, 1229, 1342, 1461, 1580, 1457],
}

# Index of each fork on its ring, offset to merger, offset of reverse
# shutter, direction through the intervening ring. Forward shutter at 1.
STANDARD = [
    [(0, 4, 5, -1), (8, 3, 5, 1), (15, 4, 5, -1), (23, 3, 5, 1)],
    [(5, 6, 7, -1), (18, 6, 7, -1), (32, 6, 7, -1), (45, 6, 7, -1)],
    [(16, 9, 10, -1), (33, 10, 11, -1), (55, 9, 10, -1), (72, 10, 11, -1)],
    [(30, 12, 13, 0), (56, 13, 15, 0), (81, 12, 13, 0), (5, 13, 15, 0)],
]
SMALL = [
    [(0, 4, 5, 1), (8, 3, 5, -1), (15, 4, 5, 1), (23, 3, 5, -1)],
    [(7, 4, 5, -1), (16, 8, 9, 1), (34, 4, 5, -1), (43, 8, 9, 1)],
    [(16, 9, 10, -1), (35, 10, 11, 1), (55, 9, 10, 1), (74, 10, 11, 1)],
    [(30, 14, 15, 0), (60, 12, 13, 0), (83, 14, 15, 0), (9, 10, 11, 0)],
]


def expand(near, sink, c, k=9):
    rings = [c]
    used = set(c)
    if len(used) != 6:
        return
    for j in range(1, k):
        prev = rings[-1]
        stubs = []
        for i, h in enumerate(prev):
            for d in near[h]:
                if d not in used:
                    stubs.append((i, d))
        if len(stubs) != 6 * j:
            return
        cur = []
        for i, (idx, u) in enumerate(stubs):
            p, v = stubs[(i + 1) % len(stubs)]
            if sink in (u, v):
                return
            gap = (p - idx) % len(prev)
            if gap not in (1, 2):
                return
            paths = []
            for x in near[u]:
                if x == sink or x in used:
                    continue
                if gap == 2:
                    if v in near[x]:
                        paths.append([u, x])
                else:
                    for y in near[x]:
                        if y != sink and y not in used and v in near[y]:
                            paths.append([u, x, y])
            if len(paths) != 1:
                return
            cur += paths[0]
        if len(set(cur)) != 6 * (2 * j + 1):
            return
        rings.append(cur)
        used.update(cur)
    return rings


def base(level):
    mesh = prepare(level, stock=1)
    n = mesh.near.tolist()
    rings = expand(n, mesh.sink, SEEDS[level])
    assert rings is not None
    spec = SMALL if level == 4 else STANDARD
    routes = {}
    backs = set()

    def wire(h, *w):
        assert h not in routes
        assert all(v in n[h] and v != mesh.sink for v in w)
        routes[h] = list(w)

    def gate(h, v):
        wire(h, v)
        discard = n[h][(n[h].index(v) + 1) % 3]
        assert discard not in backs
        backs.add(discard)

    starts = []
    out = []
    stages = []
    for k, segments in enumerate(spec):
        t = k * 2 + 2
        row = rings[t]
        p = row * 2
        forks = [p[a] for a, *_ in segments]
        if k:
            assert forks == out
        else:
            for h in forks:
                (src,) = set(n[h]) & set(rings[t - 1])
                starts.append(src)
                wire(src, h)
        out = []
        right = []
        left = []
        for j, (a, m, sh, g) in enumerate(segments):
            b = segments[(j + 1) % 4][0]
            if b < a:
                b += len(row)
            wire(p[a], p[a - 1], p[a + 1])
            for i in range(1, b - a):
                h = p[a + i]
                if i == m:
                    (v,) = set(n[h]) - set(row)
                    wire(h, v)
                    if g:
                        gap = rings[t + 1]
                        w = gap[(gap.index(v) + g) % len(gap)]
                        (z,) = set(n[w]) & set(rings[t + 2])
                        wire(v, w)
                        wire(w, z)
                        v = z
                    out.append(v)
                else:
                    v = p[a + i + (1 if i < m else -1)]
                    if i in (1, sh):
                        gate(h, v)
                        (right if i == 1 else left).append(h)
                    else:
                        wire(h, v)
        stages.append((forks, right, left))
    assert not backs.intersection(set(routes) | set(out) | {mesh.sink})
    assert len(backs) == 32
    return mesh, rings, starts, stages, out, routes, backs


def shortest(near, start, ends, used):
    paths = {start: [start]}
    todo = [start]
    for h in todo:
        if h in ends:
            return paths[h]
        for v in near[h]:
            if v not in paths and (v not in used or v in ends):
                paths[v] = paths[h] + [v]
                todo.append(v)


def connect(mesh, out, net, backs):
    n = mesh.near.tolist()
    skip = set(net) | set(out) | backs | {mesh.sink, 0, mesh.bea}

    root = out[0]
    for h in n[root]:
        if h in skip:
            continue
        opts = [u for u in n[root] if u not in skip and u != h]
        if not opts:
            continue
        (k,) = opts
        p = shortest(n, out[1], {h}, skip | {k})
        if not p:
            continue
        q = shortest(n, out[2], set(p[1:]), skip | {k})
        if q:
            tree = dict(zip(p, p[1:]))
            tree.update(zip(q, q[1:]))
            tree[h] = root
            tree[root] = k
            return tree
    raise ValueError("Need two routes to the reader")


def build(level):
    mesh, rings, starts, stages, out, net, backs = base(level)
    tree = connect(mesh, out, net, backs)
    bank, dial, mask = map(np.zeros_like, (mesh.stock, mesh.hand, mesh.mask))
    assert not (set(net) | backs | set(out)) & {0, mesh.bea}
    assert not set(tree) & (backs | set(net))
    net.update({u: [v] for u, v in tree.items()})
    for h, targets in net.items():
        ports = mesh.near[h].tolist()
        (dial[h],) = (
            k
            for k in range(3)
            if {ports[(k + i) % 3] for i in range(len(targets))} == set(targets)
        )
        bank[h] = 1
    bank[starts] = 2
    for fork, right, left in stages:
        bank[fork + right + left] = 0
    for i in range(2, 9, 2):
        specs = SMALL if level == 4 else STANDARD
        row = rings[i]
        bank[[row[(a + m) % len(row)] for a, m, _, _ in specs[i // 2 - 1]]] = 0
    bank[out] = 0
    app = replace(mesh, stock=bank, hand=dial, mask=mask, sources=starts)
    return app, stages, out, tree[out[0]]


def grants(stages, word, out, query):
    for (fork, right, left), step in zip(stages, word, strict=True):
        # One cold path at each merge. At its first payment it is still blank.
        early, late = (left, right) if step == "0" else (right, left)
        yield early, 2
        yield fork, 2
        yield late, 2
    yield [out[query]], 1
