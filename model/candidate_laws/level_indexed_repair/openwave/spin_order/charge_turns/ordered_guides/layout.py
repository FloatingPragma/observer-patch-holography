"""Construct the exact rotated arcs on the positively oriented refined faces."""

from collections import deque
from pathlib import Path
from runpy import run_path
import gzip, json

HERE = Path(__file__).resolve().parent
GEOM = run_path(str(HERE.parent / "two_apertures/orbit/enclosed/contours.py"))


def geometry(level):
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    _, a, b, _ = old["layout"]["turns"]
    assert all(tuple(r) in GEOM["TURNS"] for r in (a, b))
    assert a != b and all(
        a[a[i]] == b[b[i]] == i and a[b[i]] == b[a[i]] for i in range(12)
    )
    faces = GEOM["mesh"](level)
    by_face = {frozenset(f): i for i, f in enumerate(faces)}

    def rotation(vertices):
        perm = list(vertices)
        for depth in range(level):
            ff = GEOM["mesh"](depth)
            edges = sorted(
                {
                    tuple(sorted((u, v)))
                    for face in ff
                    for u, v in zip(face, face[1:] + face[:1])
                }
            )
            inds = {e: len(perm) + i for i, e in enumerate(edges)}
            perm.extend([inds[tuple(sorted((perm[u], perm[v])))] for u, v in edges])
        dest = []
        for f in faces:
            g = tuple(perm[v] for v in f)
            target = by_face[frozenset(g)]
            assert any(
                tuple(faces[target][i:] + faces[target][:i]) == g for i in range(3)
            )
            dest.append(target)
        return dest

    return faces, rotation(a), rotation(b)


def path(start, end, neighbors, allowed):
    todo = deque([start])
    prev = {start: None}
    while todo:
        u = todo.popleft()
        if u == end:
            result = []
            while u is not None:
                result.append(u)
                u = prev[u]
            return result[::-1]
        for v in sorted(neighbors[u]):
            if v not in prev and v in allowed:
                todo.append(v)
                prev[v] = u
    return []


def design(level, bank):
    faces, A, B = geometry(level)
    _, edges = GEOM["adjacency"](faces)
    neighbors = {h: set() for h in range(len(faces))}
    for u, v in edges.values():
        neighbors[u].add(v)
        neighbors[v].add(u)
    good = {h for h in neighbors if all(bool(bank.active[2 * h + k]) for k in (0, 1))}
    allowed = {h for h in good if {A[h], B[h], A[B[h]]} <= good}
    for x in sorted(allowed):
        ax, bx, t = A[x], B[x], B[A[x]]
        corners = {x, ax, bx, t}
        if len(corners) != 4:
            continue
        P = path(x, ax, neighbors, allowed - {bx, t})
        if not P:
            continue
        BP = [B[h] for h in P]
        if set(P) & set(BP):
            continue
        # Disjoint interiors make both arm settings simultaneously installable.
        reserve = set(P + BP) - corners
        Q = path(
            x, bx, neighbors, allowed - reserve - {A[h] for h in reserve} - {ax, t}
        )
        if not Q:
            continue
        AQ = [A[h] for h in Q]
        if set(Q) & set(AQ):
            continue
        first = P + AQ[1:]
        second = Q + BP[1:]
        if len(set(first) & set(second)) != 2:
            continue
        old = set(first + second)
        source = next((h for h in sorted(neighbors[x] - old) if h in good), None)
        witness = next(
            (h for h in sorted(neighbors[t] - old) if h in good and h != source), None
        )
        if source is None or witness is None:
            continue
        # Deform a single side of one arm across an original five-valent corner.
        for i, (u, v) in enumerate(zip(P, P[1:])):
            for corner in sorted(set(faces[u]) & set(faces[v])):
                ring = {h for h, f in enumerate(faces) if corner in f}
                if len(ring) != 5 or not ring <= good:
                    continue
                nn = {h: neighbors[h] & ring for h in ring}
                nn[u] = nn[u] - {v}
                detour = path(u, v, nn, ring)
                if len(detour) != 5 or set(detour[1:-1]) & (old | {source, witness}):
                    continue
                p_alt = P[:i] + detour + P[i + 2 :]
                translated = {B[h] for h in detour[1:-1]}
                if not translated <= good or translated & (
                    old | set(p_alt) | {source, witness}
                ):
                    continue
                closer = next(
                    (
                        h
                        for h in sorted(
                            neighbors[witness] - old - set(p_alt) - translated
                        )
                        if h in good and h != source
                    ),
                    None,
                )
                if closer is None:
                    continue
                return dict(
                    x=x,
                    source=source,
                    p=P,
                    q=Q,
                    witness=witness,
                    closer=closer,
                    p_alt=p_alt,
                )
    raise ValueError("No disjoint mounted pair with a one-corner deformation")
