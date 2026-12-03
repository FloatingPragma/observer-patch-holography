"""Exact barycentric address chart for the native screen triangles in the two archives."""
import numpy as np


# Level 13 shard zero occupies 4**10 addresses. The Level 202 archive uses
# four-byte offsets from a base divisible by 4**16. In each case the high
# address digits select one ancestor triangle; the remaining digits select
# its native children in the order used by oph_model_sim.bigboard.children.
CHART_DEPTH = {"l13": 10, "l202": 16}


def screen_coordinates(board, offsets):
    """Return integer centroid weights in the board's ordered ancestor triangle."""
    depth = CHART_DEPTH[board]
    offsets = np.asarray(offsets)
    if offsets.ndim != 1 or (offsets.size and offsets.dtype.kind not in "iu"):
        raise ValueError("Screen offsets must be a one-dimensional list of integers")
    if np.any(offsets < 0) or np.any(offsets >= 4**depth):
        raise ValueError("Offset lies outside this board's ancestor triangle")
    address = offsets.astype(np.int64)
    weights = np.ones((len(address), 3), dtype=np.int64)
    for _ in range(depth):
        child = address % 4
        address //= 4
        a, b, c = weights.T
        corner = 2*a + b + c
        # Express each child's ordered corners in its parent's coordinates.
        # Native children are (A, AB, CA), (B, BC, AB), (C, CA, BC), (AB, BC, CA).
        weights = np.column_stack((
            np.choose(child, (corner, c, b, a+c)),
            np.choose(child, (b, corner, c, a+b)),
            np.choose(child, (c, b, corner, b+c)),
        ))
    return weights
