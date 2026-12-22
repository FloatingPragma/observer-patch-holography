"""Identify the single place where the exterior mean-value law can fail."""

from itertools import combinations
import numpy as np
from flint import arb, arb_mat

from . import reader

LISTENERS = (2, 7, 15, 0, 1)


def harmonic(b):
    # The numerical solve proposes integers only. Check every equation.
    ring = reader.arms(b)
    rest = reader.senders(b)
    L = 3 * np.eye(20, dtype=int) - reader.contacts()
    left = L[np.ix_(rest, rest)]
    right = -27 * L[np.ix_(rest, ring)]
    w = np.zeros((20, 4), int)
    w[rest, :3] = np.rint(np.linalg.solve(left, right)).astype(int)
    w[ring, :3] = 27 * np.eye(3, dtype=int)
    w[b, 3] = 27
    np.testing.assert_array_equal((L @ w)[rest], 0)
    assert np.all(w >= 0) and np.all(w.sum(axis=1) == 27)
    return w


def annihilators(b, homes):
    # Select independent constraints on the clocks by exact cross products.
    matrix = harmonic(b)[list(homes)]
    if b not in homes:
        matrix = matrix[:, :3]
    size = matrix.shape[1] + 1
    for ids in combinations(range(len(homes)), size):
        rows = matrix[list(ids)]
        coeff = [0] * len(homes)
        for k, r in enumerate(ids):
            # Only the exact null-vector identity below matters.
            coeff[r] = (-1) ** k * round(np.linalg.det(np.delete(rows, k, axis=0)))
        if any(coeff):
            np.testing.assert_array_equal(np.array(coeff) @ matrix, 0)
            yield coeff


def reject_distance(b, values, homes=LISTENERS):
    """Lower bound on the largest absolute correction needed by any interpolant."""
    return max(
        (
            abs(sum(c * v for c, v in zip(row, values, strict=True)))
            / sum(map(abs, row))
            for row in annihilators(b, homes)
        ),
        default=arb(0),
    )


def extend(b, readings, homes=LISTENERS[:3]):
    """Recover every exterior sum. Return None at the source."""
    h = harmonic(b)
    if b in homes or len(homes) != 3:
        raise ValueError("Three exterior clocks are needed")
    obs = arb_mat(h[list(homes), :3].tolist())
    basis = obs.solve(arb_mat([[v] for v in readings]))
    prediction = arb_mat(h[:, :3].tolist()) * basis
    return [prediction[i, 0] if i != b else None for i in range(20)]
