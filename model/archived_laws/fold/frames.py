"""Fold port order, proper cell turns and transport of two-probe readings."""

from functools import lru_cache

from ...executable_model import carrier, symmetry

ports = tuple(range(12))
turns = symmetry.rotations()

# Oriented faces in CoreAxioms.lean. Map executable port j to Lean port lean[j].
faces = (
    (0, 1, 2),
    (0, 3, 1),
    (0, 2, 4),
    (0, 6, 3),
    (0, 4, 6),
    (1, 5, 2),
    (1, 3, 7),
    (1, 7, 5),
    (2, 8, 4),
    (2, 5, 8),
    (3, 6, 9),
    (3, 9, 7),
    (4, 10, 6),
    (4, 8, 10),
    (5, 7, 11),
    (5, 11, 8),
    (6, 10, 9),
    (7, 9, 11),
    (8, 11, 10),
    (9, 10, 11),
)
lean = (0, 1, 10, 11, 9, 3, 8, 2, 5, 7, 4, 6)


def _rings():
    successors = [{} for _ in ports]
    for face in faces:
        a, b, c = map(lean.index, face)
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            successors[i][j] = k
    rings = []
    for row in successors:
        order = [min(row)]
        for _ in range(4):
            order.append(row[order[-1]])
        if set(order) != set(row) or len(row) != 5 or row[order[-1]] != order[0]:
            raise ValueError("Broken fivefold port order")
        rings.append(tuple(order))
    if {(i, j) for i in ports for j in rings[i] if i < j} != set(carrier.CELL_SEAMS):
        raise ValueError("Oriented atlas disagrees with the cell seams")
    return tuple(rings)


R = _rings()


def _opposite(i):
    (j,) = (j for j in ports if i != j and set(R[i]).isdisjoint(R[j]) and j not in R[i])
    return j


opposite = tuple(map(_opposite, ports))


@lru_cache(maxsize=None)
def frame(marked, others):
    """Map one marked gateway to zero using only the other two local ports."""
    choices = [g for g in turns if g[marked] == 0]
    by_pair = {tuple(sorted(g[k] for k in others)): g for g in choices}
    if len(by_pair) != 5:
        raise ValueError("Ambiguous marked frame")
    return by_pair[min(by_pair)]


def move(x, src, dst):
    """Both frames map local indices to common labels. The last slot is scalar."""
    return tuple(x[src.index(i)] for i in dst) + (x[-1],)
