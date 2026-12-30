"""A second physical mounting of the eight-worker signed detector."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHARGE = run_path(str(HERE.parent / "two_analysers/charge.py"))
METER = CHARGE["METER"]
WORKERS = CHARGE["WORKERS"]
PEERS = METER["peers"]
X, D = CHARGE["X"], CHARGE["D"]
FOOTPRINT = set(WORKERS) | {v for u in WORKERS for v in PEERS(u)}


def embedding(y, p, direction):
    mapping = {X: y, D: p}
    todo = deque([(X, D)])
    seen = set()
    while todo:
        u, parent = todo.popleft()
        if u in seen:
            continue
        seen.add(u)
        old, new = PEERS(u), PEERS(mapping[u])
        i, j = old.index(parent), new.index(mapping[parent])
        for d in range(3):
            v, z = old[(i + d) % 3], new[(j + direction * d) % 3]
            if (v in mapping and mapping[v] != z) or (
                v not in mapping and z in mapping.values()
            ):
                return None
            mapping[v] = z
            if v in WORKERS and v not in seen:
                todo.append((v, u))
    assert set(mapping) == FOOTPRINT
    return mapping


GUIDE = (
    32676889,
    32676876,
    32670739,
    32670748,
    32670725,
    32670726,
    32670721,
    33358336,
    33363969,
    33360896,
)
P, Y = GUIDE[-2:]
MAP = embedding(Y, P, 1)
assert not FOOTPRINT.intersection(MAP.values())
END = MAP[32676876]
REMOTE = tuple(MAP[u] for u in WORKERS)
OUT = tuple(sorted(set(MAP.values()) - set(REMOTE)))


def phases():
    from itertools import product

    ring = [[REMOTE.index(v) if v in REMOTE else -1 for v in PEERS(u)] for u in REMOTE]
    result = []
    for doors in product(range(3), repeat=len(REMOTE)):
        reached = set()
        for i in range(len(REMOTE)):
            trail = set()
            while i >= 0 and i not in reached and i not in trail:
                trail.add(i)
                i = ring[i][(doors[i] - 1) % 3]
            if i in trail:
                break
            reached.update(trail)
        else:
            result.append(doors)
    assert len(result) == 2466
    return result
