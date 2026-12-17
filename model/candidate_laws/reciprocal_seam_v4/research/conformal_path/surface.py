"""First the planar chart limit, then the massless scalar and an overlap test."""

import json
import sys
from pathlib import Path

import numpy as np


def triangle(s):
    """Brillouin integral for two smooth aperture differences, in lattice units."""
    # Midpoint quadrature in the reciprocal primitive parallelogram. The two
    # apertures have widths one and two and both have integral one.
    size = 128 * s
    k = (np.arange(size) + 0.5 - size / 2) * (2 * np.pi / size)
    k1, k2 = k[:, None], k[None, :]
    m = 6 - 2 * (np.cos(k1) + np.cos(k2) + np.cos(k1 - k2))
    c, v0 = np.sqrt(1.5), np.sqrt(3) / 2
    r2 = (k1 * k1 + (2 * k2 - k1) ** 2 / 3) * s**2
    reader = np.exp(-r2 / 2) - np.exp(-2 * r2)
    measured = c * s / v0 * np.mean(reader**2 / (2 * np.sqrt(m * (1 - m / 36))))
    limit = (1.5 - 2 * np.sqrt(2 / 5)) / (8 * np.sqrt(np.pi))
    # Two orthogonal real angular profiles. A Gaussian time response sets
    # the ultraviolet resolution. The theoretical current variance is 1/2.
    weight = c * s / v0 / (2 * np.sqrt(m * (1 - m / 36)))
    common = 2 * np.pi * np.sqrt(2 * np.sqrt(r2)) * np.exp(-r2 / 2)
    first = common / np.sqrt(2 * np.pi)
    second = common * (2 * (s * k1) ** 2 / r2 - 1) / np.sqrt(np.pi)
    current = [
        [float(np.mean(weight * u * v)) for u in [first, second]]
        for v in [first, second]
    ]
    return {
        "inverse_spacing": s,
        "variance": measured,
        "limit": limit,
        "current": current,
    }


def overlap(collider, level):
    """Use a triangular loop of faces in the actual Collider on full enrolment."""
    sys.path.insert(0, str(collider / "science/sphere_vacuum"))
    import chart
    import vacuum

    board = chart.load(level, full=True)
    ref = vacuum.screen_vacuum(board)
    neighbours = [set() for _ in range(board.F)]
    for i, j in board.seam_faces:
        neighbours[i].add(int(j))
        neighbours[j].add(int(i))
    a, b, c = next(
        (a, b, c)
        for a in range(board.F)
        for b in sorted(neighbours[a])
        for c in sorted(neighbours[a] & neighbours[b])
        if a < b < c and all(board.area[f] == 1 for f in (a, b, c))
    )

    def seam(i, j):
        row = np.flatnonzero(np.all(board.seam_faces == sorted((i, j)), axis=1))[0]
        return {
            "owner": int(board.seam_owner[row]),
            "slot": int(board.seam_slot[row]),
            "direction": int(board.C[row, i]),
        }

    cov = ref.Xq([a, b, c])

    def var(v):
        v = np.asarray(v)
        return float(v @ cov @ v)

    # Compare the direct edge to the sum of the oriented measurements on the two
    # other edges. Read the coefficients from the actual incidence matrix.
    def row(i, j):
        idx = np.flatnonzero(np.all(board.seam_faces == sorted((i, j)), axis=1))[0]
        return board.C[idx, [a, b, c]].toarray().ravel() * board.C[idx, i]

    direct = var(row(a, c))
    return {
        "level": level,
        "faces": [a, b, c],
        "links": [seam(a, c), seam(a, b), seam(b, c)],
        "direct": direct,
        "via": var(row(a, b) + row(b, c)),
        "flipped": var(row(a, b) - row(b, c)),
    }


if __name__ == "__main__":
    ldc = Path(sys.argv[1]).resolve()
    print(
        json.dumps(
            {
                "planar": [triangle(s) for s in (1, 2, 4, 8)],
                "charts": [overlap(ldc, j) for j in (1, 2, 3)],
            },
            indent=2,
        )
    )
