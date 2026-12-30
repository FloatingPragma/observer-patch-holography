"""Physical working contacts reached from the central reader on the complete sphere."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
GRID = run_path(str(LAW / "experiments/particle_identification/levels.py"))
CENTRES = (65266, 65180, 64128)
GROUND = -1
SCALE = 10**10


def nearby(radius):
    """Enumerate an open ball on the register graph, stopping at real collectors."""
    central = CENTRES[1]
    distance = {central: 0}
    pending = deque([central])
    neighbours = {}
    while pending:
        u = pending.popleft()
        row = []
        for slot in range(3):
            v, back = GRID["door"](202, u, slot)
            assert GRID["door"](202, v, back) == (u, slot)
            if GRID["drains"](202, v):
                row.append(GROUND)
                continue
            row.append(v)
            if distance[u] < radius and v not in distance:
                distance[v] = distance[u] + 1
                pending.append(v)
        neighbours[u] = tuple(row)
    assert set(CENTRES) <= distance.keys()
    assert all(
        len(set(row) - {GROUND}) == sum(v != GROUND for v in row)
        for row in neighbours.values()
    )
    return neighbours


def network(neighbours, wire_exterior):
    """List unit edges, retaining distinct doors which terminate at ground."""
    edges = []
    for u in sorted(neighbours):
        for v in neighbours[u]:
            if v == GROUND or (wire_exterior and v not in neighbours):
                edges.append((u, GROUND))
            elif v in neighbours and u < v:
                edges.append((u, v))
    return edges
