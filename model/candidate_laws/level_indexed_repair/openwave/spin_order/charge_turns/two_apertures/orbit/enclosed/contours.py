"""Prepare simple dual contours and identify their proper rotation on each mesh."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORBIT = run_path(str(HERE.parent / "read.py"))
FACES, TURNS, _ = ORBIT["PRIOR"]["PRIOR"]["group_and_stars"]()


def mesh(level):
    faces = list(FACES)
    for _ in range(level):
        edges = sorted(
            {
                tuple(sorted((a, b)))
                for face in faces
                for a, b in zip(face, face[1:] + face[:1])
            }
        )
        start = max(max(face) for face in faces) + 1
        mid = {edge: start + i for i, edge in enumerate(edges)}
        children = []
        for a, b, c in faces:
            x, y, z = (mid[tuple(sorted(edge))] for edge in ((a, b), (b, c), (c, a)))
            children.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
        faces = children
    return faces


def adjacency(faces):
    corners = defaultdict(set)
    edges = defaultdict(list)
    for h, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            corners[a].add(b)
            corners[b].add(a)
            edges[tuple(sorted((a, b)))].append(h)
    return corners, edges


def distances(corners, pole):
    steps = {pole: 0}
    pending = deque([pole])
    while pending:
        v = pending.popleft()
        for w in corners[v]:
            if w not in steps:
                steps[w] = steps[v] + 1
                pending.append(w)
    return steps


def contour(edges, inside):
    boundary = defaultdict(list)
    for (v, w), (a, b) in edges.items():
        if (v in inside) != (w in inside):
            boundary[a].append(b)
            boundary[b].append(a)
    if not boundary or any(len(sides) != 2 for sides in boundary.values()):
        return []
    ring = [min(boundary)]
    previous = None
    while True:
        nxt = min(v for v in boundary[ring[-1]] if v != previous)
        if nxt == ring[0]:
            break
        previous = ring[-1]
        ring.append(nxt)
    return ring if len(ring) == len(boundary) else []


def enrollment(level, active_homes):
    faces = mesh(level)
    corners, edges = adjacency(faces)
    for pole in range(12):
        distance = distances(corners, pole)
        cases = {}
        for radius in range(max(distance.values())):
            inside = {v for v, steps in distance.items() if steps <= radius}
            defects = len(inside.intersection(range(12)))
            if defects not in (1, 6):
                continue
            ring = contour(edges, inside)
            name = "inner" if defects == 1 else "outer"
            if len(ring) >= 5 and set(ring) <= active_homes and name not in cases:
                cases[name] = inside, ring
        if set(cases) != {"inner", "outer"}:
            continue
        for neighbor in sorted(corners[pole]):
            inside = {pole, neighbor}
            ring = contour(edges, inside)
            shared = set(cases["inner"][1]).intersection(ring)
            if not shared or not set(ring) <= active_homes:
                continue
            start = min(shared)
            cases["deformed"] = inside, ring
            for name in ("inner", "deformed"):
                interior, circuit = cases[name]
                k = circuit.index(start)
                cases[name] = interior, circuit[k:] + circuit[:k]
            return pole, cases
    raise ValueError(f"No matched working contours on Level {level}")
