"""Incident fields for a freely read neutral trimer and weak stock."""

from collections import deque
from hashlib import sha256
from math import pi, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve

from ...row_29.forced_step.forced_step import archive, SEED

HERE = Path(__file__).resolve().parent
TREE = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 6), (2, 7), (3, 8), (3, 9)]
E = ((1, 1), (-2, 1), (1, -2))
LEVEL = 4


def require(test, detail):
    if not test:
        raise ValueError(detail)


def flat_patch(graph, reverse, source, limit):
    """Develop reciprocal slots into the plane until the first incompatible walk."""
    cells = {source: (0, 0, 1, 0, 0)}
    todo = deque([source])
    while todo:
        a = todo.popleft()
        x, y, sign, offset, distance = cells[a]
        if distance >= limit:
            continue
        for i, b in enumerate(graph[a]):
            b = int(b)
            k = (i + offset) % 3
            u, v = E[k]
            placement = x + sign * u, y + sign * v, -sign, (k - int(reverse[a, i])) % 3
            if b in cells:
                require(cells[b][:4] == placement, f"Nonplanar walk at {distance + 1}")
            else:
                cells[b] = *placement, distance + 1
                todo.append(b)
    require(
        len(set((x, y) for x, y, *_ in cells.values())) == len(cells), "Folded patch"
    )
    return {k: v[:2] for k, v in cells.items()}


def star(graph, enrolled, a):
    tips = list(map(int, graph[a]))
    tree = [a, *tips]
    if not all(enrolled[v].all() for v in tree):
        return None
    tree += [int(v) for t in tips for v in graph[t] if v != a]
    if len(set(tree)) != 10:
        return None
    return tree


def xy(point):
    u, v = point
    return np.array([(u + v / 2) / 3, v * sqrt(3) / 6])


def projection(points):
    coords = np.array([xy(point) for point in points])
    radius = np.linalg.norm(coords[0])
    require(radius > 0, "Central body")
    displacements = (coords[0] - coords) / radius
    return (
        float(radius),
        (displacements @ coords[0]).tolist(),
        (displacements @ np.array([-coords[0, 1], coords[0, 0]])).tolist(),
    )


def enroll_graph(graph, enrolled):
    a, k = np.where(enrolled)
    b = graph[a, k]
    adj = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(graph), len(graph))).tocsr()
    require((adj != adj.T).nnz == 0, "Enrollment not symmetric")
    return adj


def panel(graph, reverse, enrolled, pair=None, limit=16, level=LEVEL):
    base = 4**level - 1
    source = next(a for a in [base, *map(int, graph[base])] if all(enrolled[a]))
    if pair is not None:
        source = pair[0]
    pos = flat_patch(graph, reverse, source, limit)
    adj = enroll_graph(graph, enrolled)
    distances = shortest_path(adj, indices=source, unweighted=True)
    far = max(
        (int(i) for i in np.where(np.isfinite(distances))[0] if all(enrolled[i])),
        key=lambda i: distances[i],
    )
    if pair is not None:
        far = pair[1]
    records = []
    for center in sorted(pos):
        tree = star(graph, enrolled, center)
        if (
            not tree
            or not set(tree) <= pos.keys()
            or distances[center] < 4
            or source in tree
        ):
            continue
        r, directions, transverse = projection([pos[i] for i in tree])
        if r < 2:
            continue
        records.append(
            dict(
                center=center,
                addresses=tree,
                radius=r,
                inward=directions,
                transverse=transverse,
            )
        )
    return source, far, records, adj


def potentials(adj, vertices, demands):
    inside = np.flatnonzero(
        np.isfinite(shortest_path(adj, indices=vertices[0], unweighted=True))
    )
    rhs = np.zeros(len(adj.indptr) - 1)
    for x, q in demands:
        rhs[x] += q
    require(rhs.sum() == 0 and rhs[inside].sum() == 0, "Unbalanced preparation")
    lap = diags(adj.sum(axis=1).A1) - adj
    free = inside[1:]
    answer = np.zeros_like(rhs)
    answer[free] = spsolve(lap.tocsr()[free][:, free], rhs[free])
    require(np.max(np.abs(lap @ answer - rhs)) < 1e-10, "Failed Gauss law")
    return answer


def sphere(graph, reverse, enrolled, pair=None, limit=16, level=LEVEL):
    near, far, records, adj = panel(graph, reverse, enrolled, pair, limit, level)
    require(all(enrolled[near]) and all(enrolled[far]), "Three reciprocal leads needed")
    a = potentials(adj, (near, far), [(near, -3), *((v, 1) for v in graph[far])])
    b = potentials(adj, (near, far), [(far, -3), *((v, 1) for v in graph[near])])
    mate = potentials(adj, (near, far), [(near, -3), (far, 3)])
    for r in records:
        tree = r["addresses"]
        require(not {near, far}.intersection(tree), "Overlapping preparation")

        def field(phi):
            return [float(phi[tree[i]] - phi[tree[j]]) for i, j in TREE]

        flux = np.array(field(a))
        require(
            np.max(abs(flux + field(b))) < 1e-10
            and np.max(abs(flux - field(mate))) < 1e-10,
            "Reversal failure",
        )
        r["flux"] = flux.tolist()
    return dict(
        negative=near,
        positive_tips=list(map(int, graph[far])),
        reverse_negative=far,
        reverse_positive_tips=list(map(int, graph[near])),
        probes=records,
    )


def infinite(extra=()):
    from scipy.special import roots_legendre
    from functools import cache

    def regular(n):
        nodes, weights = roots_legendre(n)
        x = (nodes + 1) * pi / 2
        u = np.sin(x / 2)
        denominator = 2 * u * np.sqrt(3 + u**2)
        z = 2 * np.cos(x / 2) / (2 + 2 * u**2 + denominator)

        @cache
        def drop(i, j):
            return float(
                0.75
                * np.dot(
                    weights, (1 - np.cos((i + j / 2) * x) * (z ** abs(j))) / denominator
                )
            )

        def potential(x, y):
            i, a = divmod(x, 3)
            j, b = divmod(y, 3)
            require(a == b and a in (0, 1), "Off honeycomb")
            return (
                3 * drop(i, j)
                if a == 0
                else drop(i, j) + drop(i + 1, j) + drop(i, j + 1)
            )

        require(
            abs(potential(1, 1) - potential(0, 0) - 1) < 1e-10, "Wrong Coulomb unit"
        )
        rows = []
        for r in sorted(
            set(
                [2, 3, 4, 5, 6, 7, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, *extra]
            )
        ):
            tips = [(3 * r + u, v) for u, v in E]
            children = [
                (x - u, y - v)
                for x, y in tips
                for u, v in E
                if (x - u, y - v) != (3 * r, 0)
            ]
            tree = [(3 * r, 0), *tips, *children]
            volt = np.array([potential(*p) for p in tree])
            flux = [float(volt[i] - volt[j]) for i, j in TREE]
            _, inward, transverse = projection(tree)
            rows.append(dict(radius=r, flux=flux, inward=inward, transverse=transverse))
        return rows

    first, second = regular(512), regular(1024)
    require(
        max(
            abs(a - b)
            for u, v in zip(first, second, strict=True)
            for a, b in zip(u["flux"], v["flux"], strict=True)
        )
        < 1e-9,
        "Quadrature",
    )
    return first


def manifest():
    raw = (HERE.parents[2] / "runs" / "manifest.json").read_bytes()
    require(
        sha256(raw).hexdigest()
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "Release manifest changed",
    )
    meta = json.loads(raw)
    require(meta["release"] == "20261203-electric-seams-v1", "Different release")
    item = next(d for d in meta["runs"] if d["level"] == LEVEL and d["seed"] == SEED)
    return dict(
        release=meta["release"],
        manifest_sha256=sha256(raw).hexdigest(),
        sphere_sha256=item["archive_sha256"],
        level=LEVEL,
        seed=SEED,
    )


def all_probes():
    manifest()
    graph, reverse, enrolled = archive(LEVEL)
    actual = sphere(graph, reverse, enrolled)
    full = sphere(
        graph,
        reverse,
        np.ones_like(enrolled),
        (actual["negative"], actual["reverse_negative"]),
    )
    return dict(
        level=LEVEL,
        seed=SEED,
        edges=TREE,
        registered=actual,
        full=full,
        regular=infinite(),
    )


if __name__ == "__main__":
    print(json.dumps(all_probes()))
