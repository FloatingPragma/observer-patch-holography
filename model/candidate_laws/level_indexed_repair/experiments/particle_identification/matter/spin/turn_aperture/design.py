"""Construct disjoint, one-unit physical guides for the powers of a proper turn."""

from collections import deque
from pathlib import Path
from random import Random
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path[:0] = [str(HERE.parent), str(LAW)]
from check import rotations
from opening import prepare
from screen import FACES, Screen


def path(start, end, blocked, near):
    parent = {start: None}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if u == end:
            found = []
            while u is not None:
                found.append(u)
                u = parent[u]
            return found[::-1]
        for v in near[u]:
            if v not in parent and v not in blocked:
                parent[v] = u
                queue.append(v)
    return []


def design(level=3):
    screen, mesh = Screen(level), prepare(level, stock=1)
    near = {
        u: list(map(int, row[row != mesh.sink]))
        for u, row in enumerate(mesh.near[:-1])
        if mesh.active[u]
    }
    group = rotations()
    # Neighbours of vertex 0 form a genuine 72-degree cycle of a proper turn.
    adjacent = {
        i: set().union(*(set(f) for f in FACES if i in f)) - {i} for i in range(12)
    }
    g = min(r for r in group if r[0] == 0 and r[1] in adjacent[1] and r[1] != 1)
    powers = [tuple(range(12))]
    for _ in range(5):
        powers.append(tuple(g[i] for i in powers[-1]))
    assert powers[0] == powers[5] and len(set(powers)) == 5
    # Select the same incident-face flag under the turn at the ten moving
    # poles. On its two fixed vertices the five flags define the same sector.
    flag = {}
    for v in range(12):
        if v in flag:
            continue
        f = min(i for i, face in enumerate(FACES) if v in face)
        for p in powers[:-1]:
            img = {p[i] for i in FACES[f]}
            j = next(k for k, face in enumerate(FACES) if set(face) == img)
            flag.setdefault(p[v], j)
    rng = Random(419)
    for attempt in range(200):
        src, inp, gate, inlet = [], [], [], []
        for v in range(12):
            (h,) = [
                h
                for h in range(flag[v] * 4**level, (flag[v] + 1) * 4**level)
                if v in screen.homes[h]
            ]
            if 2 * h not in near or len(near[2 * h]) < 3:
                raise ValueError("Inactive flag")
            s, a = 2 * h + 1, 2 * h
            src.append(s)
            gate.append(a)
            inp.append(rng.choice(near[s]))
            inlet.append(rng.choice(near[a]))
        ends = set(src + inp + gate + inlet)
        if len(ends) != 48:
            continue
        w = rng.choice(sorted(near))
        if len(near[w]) != 3 or (set(near[w]) | {w}) & ends:
            continue
        y, clock, _ = near[w]
        excluded = ends | {w, clock}
        tree = {y: w}
        for u in gate:
            run = path(u, y, excluded - {y}, near)
            if not run:
                break
            for a, b in zip(run, run[1:]):
                if a in tree:
                    break
                tree[a] = b
        if not set(gate) <= set(tree):
            continue
        base = ends | set(tree) | {w, clock}
        guides = []
        for p in powers[:5]:
            for _ in range(100):
                occupied = base.copy()
                routes = [[] for v in src]
                order = list(range(12))
                rng.shuffle(order)
                for v in order:
                    j = p[v]
                    run = path(inp[v], inlet[j], occupied - {inlet[j]}, near)
                    if not run:
                        break
                    routes[v] = [src[v], *run, gate[j]]
                    occupied.update(run)
                if all(routes):
                    guides.append(routes)
                    break
            else:
                break
        if len(guides) == 5:
            return dict(
                level=level,
                poles=flag,
                turn=g,
                sources=src,
                inputs=inp,
                gates=gate,
                inlets=inlet,
                guides=guides,
                tree=tree,
                detector=w,
                last=y,
                clock=clock,
            )
    raise RuntimeError("No disjoint layout")


if __name__ == "__main__":
    import json

    print(json.dumps(design(), separators=(",", ":")))
