"""Match every mesh edge against the independent Collider wiring export."""

import json
import sys
from pathlib import Path

from . import sphere_history as sphere


def compare(board, level):
    g = sphere.Sphere(2**level)
    adj = [set() for _ in range(board.F)]
    for i, j in board.seam_faces:
        adj[i].add(j)
        adj[j].add(i)
    tris = [
        (i, j, k)
        for i, row in enumerate(adj)
        for j in row
        if i < j
        for k in row & adj[j]
        if j < k
    ]
    tip = next(i for i, row in enumerate(adj) if len(row) == 5)
    v = min(adj[tip])
    target = (tip, v, min(adj[tip] & adj[v]))
    m = sphere.extend(
        sphere.extensions(g.triangles), sphere.extensions(tris), g.triangles[0], target
    )
    if (
        len(m) != len(adj)
        or len(tris) != board.owners
        or any(
            {m[j] for j in row} != adj[m[i]]
            or abs(len(row) / 6 - board.area[m[i]]) > 1e-10
            for i, row in enumerate(g.adj)
        )
    ):
        raise ArithmeticError("Wiring or area mismatch")
    return {"level": level, "matched_vertices": len(m), "matched_seams": len(g.edges)}


if __name__ == "__main__":
    sys.path.insert(0, str(Path(sys.argv[1]).resolve() / "science/sphere_vacuum"))
    import chart

    print(
        json.dumps(
            [compare(chart.load(i, full=True), i) for i in range(1, 6)], indent=2
        )
    )
