"""The booked five-level generators of the twelve ports and their finite pulses."""

from functools import cache

import numpy as np

from .cell import port_service

PORTS = range(12)


@cache
def booked_generators():
    """Original oriented H[p] = P[p] − Q[p]. The returned array is read-only."""
    h = np.asarray(port_service())
    h.setflags(write=False)
    return h


def pulse(port, theta):
    """Positive phase convention exp(+i theta H_p)."""
    if port not in PORTS:
        raise ValueError("Port outside the twelve-port cell")
    h = booked_generators()[port]
    return np.eye(5) + 1j * np.sin(theta) * h - 2 * np.sin(theta / 2) ** 2 * (h @ h)
