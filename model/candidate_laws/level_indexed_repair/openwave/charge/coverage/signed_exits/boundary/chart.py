"""Choose the two regions solely from earlier bilateral contacts."""

from pathlib import Path
from runpy import run_path
from collections import deque

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
prior = run_path(str(LAW / "experiments/local_service/screening/level202/forecast.py"))
ids, edges, *_, baseline = prior["calibration"]()
G = {
    u: tuple(ids[j] if j != len(ids) else -1 for j in row)
    for u, row in zip(ids, edges, strict=True)
}
homes = {u // 2: tuple(v // 2 for v in row) for u, row in G.items() if u % 2 == 0}
assert len(G) == 2 * len(homes)
for u, row in G.items():
    assert tuple(v // 2 for v in row) == homes[u // 2]
    assert all(v == -1 or (u in G[v] and v % 2 != u % 2) for v in row)


def dist(roots):
    d = {v: 0 for v in roots}
    q = deque(roots)
    while q:
        v = q.popleft()
        for w in homes[v]:
            if w != -1 and w not in d:
                d[w] = d[v] + 1
                q.append(w)
    assert d.keys() == homes.keys()
    return d


edge = dist([u for u in homes if -1 in homes[u]])
radius = max(edge.values())
(center,) = [u for u in homes if edge[u] == radius]
assert (radius, center) == (21, 669)
depth = dist([center])


def first_odd(d):
    return min(
        (d[u], u, v) for u in homes for v in homes[u] if v != -1 and d[u] == d[v]
    )


assert first_odd(depth) == (24, 3, 9)
assert first_odd(dist([0])) == (2, 4, 9)
ring = sorted(u for u in G if depth[u // 2] == radius)


def sign(u):
    return 1 if depth[u // 2] % 2 == u % 2 else -1


def sites(i):
    return [2 * i, 2 * i + 1]


targets = sorted(homes[center]) + [
    min(i for i in homes if depth[i] == r) for r in (4, 8, 12, 16)
]
initial = sites(center)
menu = (
    [()]
    + [(u,) for i in [center, *targets] for u in sites(i)]
    + [(u, v) for i in targets for u in initial for v in sites(i)]
    + [(initial[0], initial[1])]
    + [(u, u) for u in initial]
)
assert len(menu) == len(set(menu)) == 48
