"""Check what pitch-dependent rotations can hide and test their spatial spread."""

from math import log, sqrt

import numpy as np

from ..two_lane import counts
from . import frame


def chart(k):
    """Align the gapped travelling pair with the rest pair, separately at each pitch."""
    m = 1j*frame.LEFT[0]
    h = frame.block(k)/frame.G-7*frame.I
    energy = np.linalg.norm(h)/2
    return (frame.I+h @ m/energy)/sqrt(2*(1+1/energy))


def alternative(u, k):
    return chart(frame.rotation(u) @ k) @ chart(k).conj().T


def hold(rng, *, spread):
    """Read return to the same origin, ignoring which of its four seats answered."""
    records = []
    for u in frame.RIGHT[:2]:
        if spread:
            a = np.mean([alternative(u, k) for k in frame.GRID], axis=0)
        else:
            a = u
        records.append([counts.draw(rng, np.vdot(v, v).real) for v in a.T])
    return records


def loss(k):
    """Spend one extra union-bound entry on an all-success tail per setting."""
    failure = 1-counts.bounds(k)[0]
    if k == counts.TRIALS:
        failure = min(failure, log(counts.BUDGET/.01)/counts.TRIALS+1e-10)
    return failure


def limit(witness, records):
    """Admit arbitrary unitary matrices per pitch and a common rotation of the grid."""
    distances = []
    for row, observed in zip(records, witness["residuals"], strict=True):
        if len(row) != 4:
            raise ValueError("Missing origin launch")
        variance = sum(loss(z) for z in row)
        shift = sqrt(2*frame.CELLS*variance)
        # Zero pitch needs no change. Six other pitches each have two changed products.
        distances.append(observed+2*sqrt(6)*shift/witness["gap"])
    return 2*sum(distances)
