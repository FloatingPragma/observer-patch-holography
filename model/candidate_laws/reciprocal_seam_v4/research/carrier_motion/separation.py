"""Integer witnesses for distinct positions and a nonzero three-volume.

The input is a candidate numerical solution in the three raw relay readings.
Only the test for proximity to the calibrated alphabet uses floating point.
"""

from math import isqrt

import numpy as np

SCALE = 10**13


def det(a):
    (i, j, k), (l, m, n), (p, q, r) = a
    return i * (m * r - n * q) + j * (n * p - l * r) + k * (l * q - m * p)


def closest_grid(points):
    # Compare every pair capable of improving the current minimum.
    y = points[points[:, 0].argsort()]
    best = int(abs(y[1] - y[0]).max())
    for i, line in enumerate(y[:-1]):
        stop = np.searchsorted(y[:, 0], line[0] + best)
        if stop > i + 1:
            best = min(best, int(abs(y[i + 1 : stop] - line).max(axis=1).min()))
    return best


def witness(y):
    if not np.isfinite(y).all() or np.max(abs(y)) >= 1000:
        raise ValueError("Candidate outside the checked integer range")
    return np.rint(y * SCALE).astype(np.int64)


def certify(row, b, grid, bank, pairs):
    k = isqrt(SCALE**2 // 5)
    assert 5 * k * k < SCALE**2 < 5 * (k + 1) ** 2
    alphabet = np.array([-SCALE, -k, k, SCALE], dtype=np.int64)
    slot = abs(bank[:, :, None] - alphabet / SCALE).argmin(axis=-1)
    encoded = alphabet[slot]
    if np.max(abs(bank - encoded / SCALE)) > 1e-6:
        raise ValueError("Incompatible signed calibration")
    assert grid.dtype == np.int64 and grid.shape == (b.shape[1], 3)
    assert grid.min() >= -1000 * SCALE and grid.max() <= 1000 * SCALE
    assert np.all(grid[0] == 0) and abs(b).sum(axis=0).max() <= 3
    p, q = pairs.T
    twice_d = (encoded[:, p] - encoded[:, q]).T
    # Componentwise |2*SCALE*d - twice_d| < 2. Check fixed int64 sizes.
    assert len(p) < 10000 and 2 * 3 * 2 * 1000 * SCALE + 6 * SCALE < 2**63
    twice_res = b.T @ (2 * (b @ grid) - twice_d)
    assert abs(twice_res).max() < 10**8
    # Each edge error contributes to the residual at most twice.
    total = int(abs(twice_res[1:]).sum(axis=0).max()) + 4 * len(p)
    radius = max(row["home_at_0"])
    error = (radius * total + 1) // 2
    # det is formed only with Python integers. The last bound encloses
    # all six triple products in the determinant expansion.
    first = grid[1:4].tolist()
    m = max(abs(q) for v in first for q in v)
    lower = abs(det(first)) - 6 * ((m + error) ** 3 - m**3)
    distance = closest_grid(grid) - 2 * error
    if lower <= 0 or distance <= 0:
        raise ValueError("Precision insufficient for this population")
    return {
        "origin": 0,
        "anchors": [0, 1, 2, 3],
        "radius_in_contacts": radius,
        "scale": SCALE,
        "coordinate_error_units": error,
        "least_separation_units": distance,
        "absolute_determinant_lower_units_cubed": lower,
    }
