"""The same path with its last home parked: eight live contacts and nine mobile stocks."""

from itertools import combinations

import numpy as np
from scipy.sparse import diags

from . import calendar

LAYERS = tuple(tuple(k for k in layer if k != 8) for layer in calendar.LAYERS)


def determinants(g):
    """One column per unordered 3+3 partition of six positive ranks."""
    tensors = []
    for two in combinations(range(1, 6), 2):
        order = [0, *two, *(i for i in range(1, 6) if i not in two)]
        v = g.det
        for j in range(6):
            i = order.index(j)
            while i > j:
                order[i - 1], order[i] = order[i], order[i - 1]
                v = g.signs[i - 1] @ v
                i -= 1
        tensors.append(v)
    return np.column_stack(tensors)


def guide(symmetric=False):
    """Operators of the path. As a control, replace the neutral tensor by a fully symmetric one."""
    g = calendar.Guide()
    if symmetric:
        w = g.data[0]
        for k, (swap, ix) in enumerate(g.gates):
            cc = np.repeat((w[:, k] == 1) & (w[:, k + 1] == 1), 5).astype(float)
            g.gates[k] = (diags(cc) + diags(1 - cc) @ swap, ix)
    return g
