"""Two banks of booked comparisons on a charged link with up to two side contacts."""

from math import sqrt
from operator import index

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import PHASE_DENOMINATOR, RATE

# Signed indices distinguish a single from its conjugate, even at zero charge.
BASIS = (0, *range(1, 6), *range(-1, -6, -1))
N = len(BASIS)
Q = np.array([CHARGE_THIRDS[abs(i)] * np.sign(i) for i in BASIS])
EMPTY = np.eye(N)[0]
PAIR = (1 - EMPTY) / sqrt(N - 1)
CONVERT = np.outer(EMPTY, PAIR) + np.outer(PAIR, EMPTY)


def price(field):
    return field**2 / PHASE_DENOMINATOR


def side(gain=RATE, electric=price):
    """The central charge blocks this exposure if present. Empty and pair can mix."""
    return np.diag([electric(int(q)) - electric(0) for q in Q]) - gain * CONVERT


def terminal(field, counts, sides, *, gain=RATE, electric=price, drift=0.):
    """Amplitudes just before reading. The last index orders the central alternatives.

    Each side has its own empty and ten pair words. If a centre pair was made
    the side contact has one occupied end and contributes only its blank field.
    The controller may add a common phase rate to the occupied centre arm.
    """
    t, sides = index(counts), index(sides)
    if t < 0 or sides not in (0, 1, 2):
        raise ValueError("Use a nonnegative count and zero, one or two side contacts")
    f = index(field)
    opened = expm(1j * RATE * CONVERT) @ EMPTY
    relative = np.array([electric(f + int(q)) - electric(f) for q in Q])
    occupied = opened * (1 - EMPTY) * np.exp(-1j * t * (relative + drift))
    vacant = opened[0] * EMPTY
    if sides:
        released = expm(-1j * t * side(gain, electric)) @ EMPTY
        for _ in range(sides):
            vacant = np.multiply.outer(released, vacant)
            occupied = np.multiply.outer(EMPTY, occupied)
    return vacant + occupied


def reports(field, counts, sides, label=-5, *, copied=False, **settings):
    """Unconditional probabilities for an all-empty report, indexed by sign and phase.

    The inverse source acts on the centre only. Every occupied outer end
    guarantees a failed all-empty report regardless of that last operation.
    """
    if label not in BASIS[1:]:
        raise ValueError("Select one member of the pair")
    arm = terminal(field, counts, sides, **settings).reshape(-1, N)[0]
    inverse = expm(-1j * RATE * CONVERT)[0]
    results = []
    for sign in (1, -1):
        contribution = inverse * arm
        contribution[BASIS.index(label)] *= sign
        a, b = contribution[0], sum(contribution[1:])
        if copied:
            results.append([float(abs(a)**2 + abs(b)**2)] * 4)
        else:
            results.append([float(abs(p*a + b)**2) for p in (1, 1j, -1, -1j)])
    return np.array(results)
