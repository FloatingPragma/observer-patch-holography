"""Original midpoint-flux radial well and signed converter used by the mounted probes."""

import numpy as np

FULL_SCALE = 2**23 - 1


def original_radial(angular=1):
    spacing = 1 / 16
    radius = np.arange(1, 4096) * spacing
    substep = spacing / 1024
    offsets = substep * (np.arange(1024) + 0.5)
    drops = np.empty_like(radius)
    for i in range(0, len(radius), 128):
        midpoints = radius[i : i + 128, None] + offsets
        drops[i : i + 128] = np.sum(substep / midpoints**2, axis=1)
    potential = -np.cumsum(drops[::-1])[::-1]
    diagonal = 1 / spacing**2 + angular * (angular + 1) / (2 * radius**2) + potential
    return radius, diagonal, -1 / (2 * spacing**2)
