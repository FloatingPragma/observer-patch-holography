"""Independent route audit and a bounded native beacon experiment on the physical Level 202 chart."""
import argparse
from collections import deque
from dataclasses import replace
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import contact, engine
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW / "experiments" / "particle_identification" / "energy" / "recoil"))
import sphere
from sphere202 import neighbours
from screen import Screen


def cell(level, x, down):
    """Physical triangle at the centroid of (x,0)'s up/down cell on base face zero."""
    w = 3 * 2**level
    p, q = 3*x + 1 + down, 1 + down
    home = 0
    for _ in range(level):
        w //= 2
        a, b, c = 2*w-p-q, p, q
        if a > w:
            digit = 0
        elif b > w:
            digit, p, q = 1, c, a
        elif c > w:
            digit, p, q = 2, a, b
        else:
            digit, p, q = 3, w-a, w-b
        home = 4*home + digit
    return home


def route_check():
    for level in range(1, 6):
        screen = Screen(level)
        width = 2**level
        start, end = 0, 4**(level-1)
        dist, count = {start: 0}, {start: 1}
        queue = deque([start])
        while queue:
            v = queue.popleft()
            for u in screen.across[v].tolist():
                if u not in dist:
                    dist[u], count[u] = 1 + dist[v], 0
                    queue.append(u)
                if dist[u] == dist[v] + 1:
                    count[u] += count[v]
        path = [cell(level, i, down) for i in range(width) for down in (False, True)
                if i < width-1 or not down]
        assert path[0] == start and path[-1] == end
        assert all(v in screen.across[u] for u, v in zip(path, path[1:]))
        assert len(path)-1 == dist[end] == 2*width-2 and count[end] == 1
        mesh = engine.prepare(level, stock=1)
        blockers = [h for h in path if not mesh.active[2*h]]
        assert blockers == ([396] if level == 5 else [])
    assert cell(202,17,True) == 396 and sphere.drain(396)
    assert cell(202,0,False) == 0 and cell(202,1,False) == 1
    print("Five unique bare routes; triangle 396 blocks the level 5 and physical level 202 edge route")


def level202():
    # Eight ordinary two-lane visits = sixteen half-visits. A causal influence
    # can traverse at most one edge on a half-visit. Add a halo around BOTH
    # endpoint homes and fix the externally supplied opening hand to zero.
    cycles = 8
    caller, near_responder = 0, 2
    depth = {home: 0 for home in (0, 1)}
    queue = deque(depth)
    while queue:
        u = queue.popleft()
        if depth[u] == 2*cycles+1:
            continue
        for v in neighbours(u):
            if v not in depth:
                depth[v] = depth[u]+1
                queue.append(v)
    opening = sphere.native_map({2*h for h in depth})
    near_slot = 2 * opening.names.index(near_responder // 2)
    # Match whole-level nominal ascending priority; run the same local reply
    # protocol and then a muted one. Remote labels are cleared in both cases.
    priority = opening.priority.copy()
    for u in range(opening.sink):
        selected = sorted(int(v) for v in priority[u] if v >= 0)
        priority[u] = selected + [-1] * (3 - len(selected))
    opening = replace(opening, priority=priority)
    result = {}
    for kind in ("prompt", "mute"):
        raw = contact(opening, near_slot, kind, cycles)
        # Use physical IDs in the evidence. No clipping reaches the two books.
        def physical(station):
            if station == -1:
                return -1
            return str(2 * opening.names[station//2] + station%2)
        for key in ("caller", "responder"):
            for ids in ("priority", "near"):
                raw[key][ids] = [physical(u) for u in raw[key][ids]]
            raw[key]["station"] = physical(raw[key]["station"])
        for chain in raw["chains"].values():
            for hop in chain:
                hop[0], hop[1] = physical(hop[0]), physical(hop[1])
        result[kind] = raw
    return dict(haloRadius=2*cycles+1, haloHomes=len(depth), caller=str(caller),
                localResponder=str(near_responder), cycles=cycles, runs=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    route_check()
    evidence = level202()
    path = HERE / "local-202.json"
    if args.write:
        path.write_text(json.dumps(evidence, indent=2) + "\n")
    else:
        assert evidence == json.loads(path.read_text())
    print("Physical Level 202 bounded local beacon verified")
