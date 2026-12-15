"""Identify the sign of a pair of spatial half-turns on a delivered charge."""

import numpy as np

from .. import spatial
from . import bank as b


def axes(n, speed=b.SLOPE):
    """Odd contact blocks fix the spin frames, up to scalar phases."""
    out = []
    for k in np.eye(3)*np.pi/2:
        odd = (spatial.spatial(n, k, speed)-spatial.spatial(n, -k, speed))[:2, :2]
        out.append(odd/np.sqrt(np.trace(odd.conj().T @ odd).real/2))
    return np.array(out)


def order(turns):
    """The two orders implement the same orbital map. Return the central sign."""
    a, b = turns[:2]
    first, second = a @ b, b @ a
    relative = first.conj().T @ second
    for sign in (-1, 1):
        if np.allclose(relative, sign*np.eye(2), atol=1e-12, rtol=0):
            return sign
    raise ValueError("No common signed rotation")


def compare(n, side, rates, options):
    """Four fresh comparisons at the receiving box, with one control port each."""
    turns = axes(n, options.get("speed", b.SLOPE))
    sign = order(turns)
    # The source branch adds or removes one lower from an even bank.
    # X minus after both turns measures X plus before the turns.
    occupancy = rates[1, 0, 0]
    target = b.TAPS[1].conj() @ turns[0] @ turns[1] @ b.PLUS
    if not np.isclose(abs(target), 1.):
        raise ValueError("The chosen terminal port does not follow the rotation")
    # Bare address rotations commute but fail to preserve the generator.
    bare = order(np.stack([np.eye(2), np.eye(2)]))
    def branch(parity, central, hit):
        minus = (1-central**(parity % 2))/2
        return [minus, hit*minus]

    return np.array([branch(side, sign, occupancy), branch(0, sign, .5),
                     branch(side, bare, rates[1, 0, 1]),
                     [.5, occupancy/2]])
