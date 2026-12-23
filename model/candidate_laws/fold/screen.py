"""Build the oriented Fold atlas on the repository's native federations."""

from collections import Counter, defaultdict, deque
from hashlib import sha256
from itertools import permutations

import numpy as np

from ...executable_model import carrier
from ...executable_model.refinement import DEPOSIT_SHA256
from .frames import faces, frame

NATIVE = (
    "99870398e3d516f899c600e9bf25ba53c7f513142ba8facbe1cedd94b23f915b",
    "c7d4ad87b09d9158a3d9be60c537d1aaecc69e951e6a9979e505e0162e134d4b",
    "e7273bbd0e814abf49f3a333ecfe58a542262aee7d2399db677d15c19fcac673",
)


def _native(level):
    path = carrier.HERE / "carriers" / f"FEDERATION_LEVEL{level}.npz"
    if sha256(path.read_bytes()).hexdigest() != NATIVE[level]:
        raise ValueError(f"Carrier checksum mismatch at level {level}")
    return path, carrier.federation(level)


def _edges(triangle):
    a, b, c = triangle
    return (a, b), (b, c), (c, a)


def _refine(triangles):
    edges = {tuple(sorted(e)) for t in triangles for e in _edges(t)}
    mids = {e: i for i, e in enumerate(sorted(edges), max(map(max, triangles)) + 1)}
    children = []
    for a, b, c in triangles:
        x, y, z = (mids[tuple(sorted(e))] for e in _edges((a, b, c)))
        children.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
    return children, mids


def _local(mesh):
    local = defaultdict(dict)
    for x, y in mesh.external:
        local[x // 12][y // 12] = x % 12
        local[y // 12][x // 12] = y % 12
    if len(local) != mesh.cells or any(
        len(set(row.values())) != 3 for row in local.values()
    ):
        raise ValueError("Expected three distinct gateways per home")
    return local


def _corners(graph):
    """A corner is shared by a short circuit of five or six homes."""
    found = set()

    def visit(path):
        if len(path) >= 5 and path[0] in graph[path[-1]]:
            found.add(min(path, path[:1] + path[:0:-1]))
        if len(path) < 6:
            for j in graph[path[-1]]:
                if j > path[0] and j not in path:
                    visit(path + (j,))

    for i in graph:
        visit((i,))
    sides = Counter(
        tuple(sorted((h, ring[j - 1]))) for ring in found for j, h in enumerate(ring)
    )
    assert len(sides) == 3 * len(graph) // 2 and set(sides.values()) == {2}
    assert len(graph) - len(sides) + len(found) == 2
    return sorted(found)


def _atlas(triangles, graph, cycles, parent):
    """Fix one face by ordered children. Propagate its orientation by shared edges."""
    stars = {h: {k for k, ring in enumerate(cycles) if h in ring} for h in graph}
    assert all(len(t) == 3 for t in stars.values())
    start = min(h for h in graph if any(len(cycles[k]) == 5 for k in stars[h]))
    owner = {e: i for i, t in enumerate(triangles) for e in _edges(t)}
    assert len(owner) == 3 * len(graph)

    def propagate(labels):
        homes = {0: start}
        vertices = dict(zip(triangles[0], labels))
        queue = deque([0])
        while queue:
            i = queue.popleft()
            for a, b in _edges(triangles[i]):
                j = owner[b, a]
                shared = {vertices[a], vertices[b]}
                (h,) = (h for h in graph[homes[i]] if shared <= stars[h])
                if j in homes:
                    if homes[j] != h:
                        return None
                    continue
                homes[j] = h
                (k,) = stars[h] - shared
                (c,) = set(triangles[j]) - {a, b}
                if vertices.setdefault(c, k) != k:
                    return None
                queue.append(j)
        return homes, vertices

    solutions = [s for p in permutations(sorted(stars[start])) if (s := propagate(p))]
    if parent is None:
        # Even a level-zero-only replay uses the first refinement as its anchor.
        children = _local(_native(1)[1])
        parents = [{h // 4 for h in children[k]} - {0} for k in range(3)]
        anchor = {}
        for k, (a, b) in enumerate(_edges(triangles[0])):
            (anchor[owner[b, a]],) = parents[k] & parents[(k + 1) % 3]
        matches = [(h, v) for h, v in solutions if anchor.items() <= h.items()]
    else:
        matches = [
            (h, v) for h, v in solutions if all(h[i] // 4 == parent[i // 4] for i in h)
        ]
    ((homes, vertices),) = matches
    assert set(homes.values()) == set(graph) and set(vertices.values()) == set(
        range(len(cycles))
    )
    assert all(
        {vertices[j] for j in t} == stars[homes[i]] for i, t in enumerate(triangles)
    )
    return homes, vertices, len(solutions)


def screens():
    """Yield metadata, neighbours, frames, faces, side owners and marked addresses."""
    triangles, parent = faces, None
    addresses = {e: e for t in triangles for e in _edges(t)}
    for level, digest in enumerate(NATIVE):
        path, mesh = _native(level)
        local = _local(mesh)
        cycles = _corners(local)
        homes, vertices, solutions = _atlas(triangles, local, cycles, parent)
        at = {homes[i]: tuple(t) for i, t in enumerate(triangles)}
        sides = {e: h for h, t in at.items() for e in _edges(t)}
        node = {h: sorted(local[h]) for h in at}
        charts = {}
        for h, t in at.items():
            assert {sides[b, a] for a, b in _edges(t)} == set(node[h])
            for corner in t:
                (away,) = (j for j in node[h] if corner not in at[j])
                marked = local[h][away]
                others = tuple(sorted(set(local[h].values()) - {marked}))
                charts[h, corner] = frame(marked, others)

        # Independent winding diagnostic only. No positions enter the atlas.
        checks = 0
        if level <= 1:
            with np.load(path, allow_pickle=False) as data:
                z = data["cell_centers"]
            for t in at.values():
                assert np.linalg.det([z[sides[b, a]] for a, b in _edges(t)]) > 0
                checks += 1
        meta = dict(
            level=level,
            native_sha256=digest,
            deposit_sha256=DEPOSIT_SHA256[level],
            seam_digest=carrier.seam_digest(mesh),
            faces=at,
            tri_to_native=homes,
            vertices=vertices,
            solutions_at_anchor=solutions,
            orientation_checks=checks,
            physical_cycles=cycles,
            addresses=[[list(k), list(v)] for k, v in sorted(addresses.items())],
            charts=[[i, a, list(f)] for (i, a), f in sorted(charts.items())],
        )
        yield meta, node, charts, at, sides, addresses
        parent = homes
        triangles, mids = _refine(triangles)
        addresses = {
            k: (a, mids[tuple(sorted((a, b)))]) for k, (a, b) in addresses.items()
        }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the atlas checks with assertions enabled")
    for meta, node, charts, *_ in screens():
        print(meta["level"], len(node), len(charts), meta["native_sha256"])
