"""Check the closed wiring and turn measured face fluxes into a flat preparation."""

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye

from ..selection import check_cuts
from .law import ORDER


@dataclass(frozen=True)
class Surface:
    incidence: csr_matrix
    tree: tuple[tuple[int, int, int], ...]

    def correct(self, reported):
        """One link shift per non-root face, working from the leaves."""
        z = np.asarray(reported)
        if z.shape != (self.incidence.shape[0],) or not np.issubdtype(z.dtype, np.integer):
            raise ValueError("Need one residue per face")
        z = z.astype(np.int64) % ORDER
        shifts = np.zeros(self.incidence.shape[1], dtype=np.int64)
        for child, parent, edge in reversed(self.tree):
            shifts[edge] = (-self.incidence[child, edge]*z[child]) % ORDER
            z[parent] += self.incidence[parent, edge]*shifts[edge]
        if z[0] % ORDER:
            raise ValueError("Incompatible face reports")
        return shifts


def surface(g):
    """Certify that zero curl leaves only vertex rephasings."""
    check_cuts(g)
    edges = {(int(x), int(y)): j for j, (x, y) in enumerate(zip(g["ei"], g["ej"], strict=True))}
    faces = g["corner_loops"]
    if g["n"]-len(edges)+len(faces) != 2:
        raise ValueError("Unexpected cycle rank")
    rows, cols, signs = [], [], []
    uses = [[] for _ in edges]
    for j, loop in enumerate(faces):
        for x, y in zip(loop, list(loop[1:])+[loop[0]], strict=True):
            i = edges[min(x, y), max(x, y)]
            rows.append(j)
            cols.append(i)
            signs.append(1 if x < y else -1)
            uses[i].append(j)
    incidence = coo_matrix((signs, (rows, cols)), shape=(len(faces), len(edges))).tocsr()
    if np.any(incidence.sum(axis=0)):
        raise ValueError("Inconsistent face orientations")
    tree, queue, seen = [], [0], {0}
    for parent in queue:
        for i in incidence.getrow(parent).indices:
            left, right = uses[i]
            child = right if parent == left else left
            if child not in seen:
                tree.append((child, parent, int(i)))
                queue.append(child)
                seen.add(child)
    if len(seen) != len(faces):
        raise ValueError("Disconnected face graph")
    return Surface(incidence, tuple(tree))


def affected(g, order=8):
    """How many diagonal moments can one nonzero face change at each degree?"""
    board = surface(g)
    n = g["n"]
    ends = np.column_stack((g["ei"], g["ej"])).ravel()
    edge = csr_matrix((np.ones(len(ends), dtype=np.int32),
                       (np.arange(len(ends))//2, ends)), shape=(len(ends)//2, n))
    faces = abs(board.incidence)
    lengths = faces.getnnz(axis=1)
    ball = eye(n, dtype=np.int32, format="csr")
    counts = []
    for _ in range(order):
        used = ball @ edge.T
        used.data[:] = 1
        ball = used @ edge
        ball.data[:] = 1
        rank = used.getnnz(axis=1) - ball.getnnz(axis=1) + 1
        interior = (used @ faces.T).tocsr()
        interior.data = (interior.data == lengths[interior.indices]).astype(np.int32)
        interior.eliminate_zeros()
        if np.any(rank != interior.getnnz(axis=1)):
            raise ValueError("The included faces do not certify every local cycle")
        counts.append(int(interior.getnnz(axis=0).max()))
    return tuple(counts)


def face_spread(info, law, r, counts):
    """Upper bound on the loss of sea energy per nonzero face, including the tail."""
    bound = 0.
    for strength, copies in law.blocks().values():
        mass = strength*r
        top = sqrt(mass**2 + info.norm_squared)
        ratio = (top-mass)/(top+mass)
        coefficient = 1.
        total = 0.
        for j, count in enumerate(counts, start=1):
            coefficient *= ratio*abs(j-1.5)/j
            total += coefficient*count
        total += coefficient*ratio*info.homes/(1-ratio)
        bound += 4*(top+mass)*copies*total
    return bound
