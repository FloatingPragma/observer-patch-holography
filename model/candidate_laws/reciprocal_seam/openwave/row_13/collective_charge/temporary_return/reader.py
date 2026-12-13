"""Two terminal phase comparisons from disclosed settings and local records."""

from itertools import product

import numpy as np

PRODUCTS = ("XX", "XY", "YX", "YY")
SIGNS = (1, -1)


def settings(grid):
    if grid == "eight":
        return [(a, 7 * a % 24) for a in (0, 3, 4, 8, 9, 12, 18, 20)]
    if grid == "nine":
        return list(product((0, 8, 16), repeat=2))
    raise ValueError(f"Unknown settings grid: {grid}")


def weights(grid):
    masks = settings(grid)
    if grid == "nine":
        return np.exp(-2j * np.pi * np.array([[a + s * b for a, b in masks]
                                              for s in SIGNS]) / 24) / 9
    rows = np.zeros((2, len(masks)), complex)
    for row, sign in zip(rows, SIGNS, strict=True):
        indices = [i for i, (a, b) in enumerate(masks) if (a - sign * b) % 24 == 0]
        nodes = np.exp(2j * np.pi * np.array([masks[i][0] for i in indices]) / 24)
        for k, i in enumerate(indices):
            z = nodes[k]
            row[i] = z**2 / np.prod(z - np.delete(nodes, k))
    return rows


def accepted(contacts, outward, tolerance=0):
    """Use unordered load checks, leaving the two orientations coherent."""
    return (len(contacts) == 2 and all(sorted(p) == [4, 5] for p in contacts)
            and len(outward) == 8 and abs(sum(outward)) <= tolerance)


def mean(positive, negative, rejected):
    if min(positive, negative, rejected) < 0:
        raise ValueError("Negative trial count")
    return (positive - negative) / (positive + negative + rejected)


def coefficients(grid, records):
    """Records give unconditioned means in the order XX, XY, YX, YY."""
    if set(records) != set(settings(grid)):
        raise ValueError("The disclosed masks do not cover the grid exactly")
    raw = np.array([records[mask] for mask in settings(grid)], float)
    if raw.shape != (len(records), len(PRODUCTS)) or not np.isfinite(raw).all():
        raise ValueError("One finite mean per product and mask is required")
    if np.max(abs(raw)) > 1:
        raise ValueError("A product mean must lie in [-1, 1]")
    xx, xy, yx, yy = raw.T
    channels = [xx - yy + 1j * (yx + xy), xx + yy + 1j * (yx - xy)]
    return np.sum(weights(grid) * channels, axis=1)


def compare(grid, records, reference):
    signal = coefficients(grid, records)
    blank = coefficients(grid, reference)
    if np.any(abs(blank) == 0):
        raise ValueError("Zero reference coefficient")
    return signal, blank, signal / blank
