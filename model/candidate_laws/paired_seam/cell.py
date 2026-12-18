"""The registered twelve responses and the clock they generate in Paired Seam."""

from functools import cache

import numpy as np

from ..reciprocal_seam_v5.base.cell import port_service
from ..reciprocal_seam_v5.spheres import preparation

BLOCKS = {"colour": slice(0, 3), "weak": slice(3, 5)}


@cache
def weights():
    """Square each current before summing. The sign of a pulse matters for charge."""
    ports = np.asarray(port_service())
    if np.linalg.matrix_rank(ports.reshape(12, -1)) != 12:
        raise ValueError("Incomplete port response")
    cost = (ports @ ports).sum(axis=0)
    centre = ports.sum(axis=0) / 2
    result = {}
    for name, block in BLOCKS.items():
        eye = np.eye(5)[block]
        # Check the whole action including the off-block entries.
        def scalar(matrix):
            rows = matrix[block]
            value = round(float(rows[0, block.start].real))
            if not np.allclose(rows, value * eye, atol=1e-12, rtol=0):
                raise ValueError("Port sum does not act by one integer on a block")
            return value

        result[name] = (scalar(cost), scalar(centre), 2 * len(eye))
    return result


def beat():
    """Difference of the two neutral pair costs in generator units."""
    return 2 * (weights()["weak"][0] - weights()["colour"][0])


def corner(level, slot):
    """Oriented corner through owner 0. Use only the two wiring arrays."""
    board = preparation(level)
    graph, reverse = board["neighbors"], board["reverse"]
    if slot not in range(3):
        raise ValueError("Need one of the three gateways")
    x, p = 0, slot
    owners = []
    while x not in owners:
        owners.append(x)
        y, back = int(graph[x, p]), int(reverse[x, p])
        if graph[y, back] != x or reverse[y, back] != p:
            raise ValueError("Nonreciprocal gateway")
        x, p = y, (back + 1) % 3
    if (x, p) != (0, slot) or len(owners) not in (5, 6):
        raise ValueError("Not a native corner")
    return tuple(owners)
