"""Fill the negative side of the store by a reversible port experiment."""

import numpy as np

from ..two_lane.prepare import ReflectedFill
from . import frame


def occupied(sign):
    """Split one stock over each disjoint pair, retaining the positive output."""
    m = np.argmax(abs(sign), axis=0)
    return ((np.eye(len(sign))+sign)[:, m > np.arange(len(sign))])/np.sqrt(2)


def fill(n=176):
    data = {}
    audit, sectors = [], []
    for waves, sign in frame.reversal_pairs():
        free = frame.across(waves)
        state, checks = ReflectedFill(free, sign, occupied(sign), n).run()
        audit.append(checks)
        sectors.append(state)
        for j, k in enumerate(waves):
            data[tuple(k)] = state[4*j:4*j+4, 4*j:4*j+4]
    return np.stack([data[tuple(k)] for k in frame.GRID]), audit, sectors
