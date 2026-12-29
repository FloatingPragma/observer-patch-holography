"""Exact recovery from short vectors of counts. The decoder sees no seals."""

from itertools import combinations

import numpy as np

from ..fields.readings import distance

PANELS = (
    (11, 43, 53, 2, 48, 44, 72, 21, 16, 24),
    (64, 31, 73, 41, 14, 28, 8, 36, 1, 52),
)
# All entries are bounded by p. Products sum at most 100 terms and
# fit in int64. A nonzero minor mod p proves independence over the reals.
P = 1_000_003


def shells(graph):
    paths = distance(graph)
    hops = np.array([[row[j] for j in range(len(graph))] for row in paths])
    return (hops[:, None, :] == np.arange(12)[None, :, None]).astype(np.int64)


def eliminate(matrix):
    """Return row operations and pivots, with the reduced rows first."""
    rows, width = matrix.shape
    work = np.concatenate((matrix, np.eye(rows, dtype=np.int64)), axis=1) % P
    pivots = []
    for col in range(width):
        k = len(pivots)
        choices = np.flatnonzero(work[k:, col])
        if not len(choices):
            continue
        i = k + choices[0]
        work[[k, i]] = work[[i, k]]
        pivot = work[k] * pow(int(work[k, col]), -1, P) % P
        work -= work[:, col:col+1] * pivot
        work %= P
        work[k] = pivot
        pivots.append(col)
    return work[:len(pivots), width:], pivots


def panel_inverses(design, panel):
    if len(set(panel)) != 10:
        raise ValueError("Require ten distinct listeners")
    for group in combinations(panel, 8):
        matrix = design[list(group), :10].reshape(80, 80)
        inverse, pivots = eliminate(matrix)
        if len(pivots) != 80 or not np.array_equal(inverse @ matrix % P, np.eye(80)):
            raise ValueError("Unresolved field")
        yield group, inverse


def solve(group, inverse, reports):
    """Each retained listener discloses exactly ten counts."""
    y = np.array([reports[h] for h in group])
    if y.shape != (8, 10) or y.dtype.kind not in "iu" or np.any((y < 0) | (y > 80)):
        raise ValueError("Invalid count report")
    return inverse @ y.astype(np.int64).ravel() % P


def correct(design, panel, inverses, reports):
    """Allow one unknown listener to replace its entire count report."""
    if set(reports) != set(panel):
        raise ValueError("Missing listener")
    for group, inverse in inverses:
        candidate = solve(group, inverse, reports)
        if np.any(candidate > 1):
            continue
        bad = tuple(h for h in panel
                    if not np.array_equal(design[h, :10] @ candidate, reports[h]))
        if len(bad) <= 1:
            return candidate, bad
    raise ValueError("No binary recovery with one faulty listener")


def local_system(design, centre):
    """Nearby observers, ten counts each. Return the possible lost contrast."""
    nearby = np.flatnonzero(design[centre, :3].sum(axis=0))
    matrix = design[nearby, :10].reshape(100, 80)
    left, pivots = eliminate(matrix)
    if len(pivots) == 80:
        return nearby, left, pivots, None
    if len(pivots) != 79:
        raise ValueError("Expected at most one lost contrast")
    col, = set(range(80)) - set(pivots)
    z = np.zeros(80, dtype=np.int64)
    z[col] = 1
    z[pivots] = (-left @ matrix[:, col] + P//2) % P - P//2
    # Certify the integer relation, even at the last two collections.
    if np.any(design[nearby] @ z) or np.max(abs(z)) != 1:
        raise ValueError("Invalid null vector")
    return nearby, left, pivots, z


def local_candidates(design, system, counts):
    nearby, left, pivots, z = system
    b = np.asarray(counts)
    if b.shape != (10, 10) or b.dtype.kind not in "iu" or np.any((b < 0) | (b > 80)):
        raise ValueError("Invalid local report")
    base = np.zeros(80, dtype=np.int64)
    base[pivots] = left @ b.astype(np.int64).ravel() % P
    # The free variable, if present, must itself be zero or one.
    candidates = [base] if z is None else [base, (base+z) % P]
    return [v for v in candidates if np.max(v) <= 1 and
            np.array_equal(design[nearby, :10] @ v, b)]


def select(candidates, bearing, bit):
    matches = [v for v in candidates if bearing @ v % 2 == bit]
    if len(matches) != 1:
        raise ValueError("Unresolved or inconsistent bearing")
    return matches[0]
