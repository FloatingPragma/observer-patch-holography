"""Exact integer tests for a proposed two-observer correlation measurement."""

from itertools import product
from math import sqrt
import json
import numpy as np
from ...chime import ports

AXES = [0, 1, 4, 5, 8, 9]
S = np.array(
    [
        [0, 1, -1, 1, -1, -1],
        [1, 0, -1, 1, 1, 1],
        [-1, -1, 0, 1, -1, 1],
        [1, 1, 1, 0, -1, 1],
        [-1, 1, -1, -1, 0, 1],
        [-1, 1, 1, 1, 1, 0],
    ],
    dtype=int,
)
UNIT = np.eye(6, dtype=int)


def check(frame, sign):
    """Bind the two frames to the model before checking the integer inequalities."""
    s = sign * S
    np.testing.assert_array_equal(s @ s, 5 * UNIT)
    np.testing.assert_array_equal(s.T, s)
    np.testing.assert_array_equal(np.diag(s), np.zeros(6, int))
    u = frame[AXES]
    np.testing.assert_allclose(u @ u.T, UNIT + s / sqrt(5), rtol=0, atol=1e-14)
    np.testing.assert_allclose(frame[ports.OPPOSITE[AXES]], -u, rtol=0, atol=1e-14)
    if sorted(AXES + ports.OPPOSITE[AXES].tolist()) != list(range(12)):
        raise ValueError("orientation")
    x = np.array(list(product((-1, 1), repeat=6)), int)
    diagonal = x @ x.T
    value = x @ (UNIT + 3 * s) @ x.T
    if value.max() != 36 or value.min() != -36:
        raise ValueError("local value")
    # Two explicit local distributions. Coordinates are integer sums, before averaging.
    counts = []
    for d, count, expected in ((6, 12, 12 * UNIT + 4 * s), (0, 40, 16 * s)):
        a, b = np.where((value == 36) & (diagonal == d))
        if len(a) != count or x[a].sum(0).any() or x[b].sum(0).any():
            raise ValueError("marginals")
        np.testing.assert_array_equal(x[a].T @ x[b], expected)
        counts.append(len(a))
    if np.count_nonzero(value == 36) != sum(counts):
        raise ValueError("unaccounted strategy")
    return dict(
        local=int(value.max()), strategies=value.size, saturating=counts, sign=sign
    )


def report():
    q = 6 + 18 * sqrt(5)
    return dict(
        axes=AXES,
        ordinary=check(ports.N, 1),
        conjugate=check(ports.M, -1),
        quantum=q,
        visibility=36 / q,
        uniform_error=(q - 36) / 96,
        port_chsh_visibility=2 / (1 + 3 / sqrt(5)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
