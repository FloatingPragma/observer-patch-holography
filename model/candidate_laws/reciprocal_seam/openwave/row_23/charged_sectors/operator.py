"""All target placements and windings, with a single external loading port."""

from itertools import permutations

import numpy as np
from scipy.sparse import coo_matrix

from ....electric import CHARGE_THIRDS, swap_term


def fields(configuration):
    """A field is fixed by Gauss and one integer turn on the last edge."""
    c, lower, b = configuration
    labels = [0] * 10
    if c >= 0:
        labels[c] = 1
    if lower >= 0:
        labels[lower] = 5
    out = [b] * 10
    for position in [c, lower]:
        if position >= 0:
            for k in range(position):
                out[k] -= CHARGE_THIRDS[labels[position]]
    total = sum(CHARGE_THIRDS[x] for x in labels)
    for k in range(10):
        assert out[k] - out[k - 1] == CHARGE_THIRDS[labels[k]] - (
            total if k == 0 else 0
        )
    return labels, out


def row(state):
    labels, reading = fields(state)
    diag = sum(x * x for x in reading)
    neighbors = []
    for i in range(10):
        k = (i + 1) % 10
        a, b = labels[i], labels[k]
        if a == b:
            continue
        move = swap_term(a, b, reading[i])
        assert move.amplitude == 1
        sites = labels.copy()
        sites[i], sites[k] = move.left, move.right
        electric = reading.copy()
        electric[i] = move.flux
        endpoint = tuple(sites.index(x) if x in sites else -1 for x in (1, 5)) + (
            electric[-1],
        )
        assert fields(endpoint) == (sites, electric)
        neighbors.append(endpoint)
        # Eighteenths. One odd projector per unequal bond.
        diag += 9 + 144 * ((a == 0) != (b == 0))
    return diag, neighbors


class Domain:
    """Order by total signed flux S. Keep exact integer rows for residual checks."""

    def __init__(self, mixed, limit):
        configs = {}
        places = (
            list(permutations(range(10), 2)) if mixed else [(c, -1) for c in range(10)]
        )
        for c, lower in places:
            for b in range(-limit // 10 - 6, limit // 10 + 7):
                state = (c, lower, b)
                s = sum(fields(state)[1])
                if abs(s) <= limit:
                    configs[state] = s
        self.states = sorted(configs)
        self.axis = [configs[t] for t in self.states]
        self.index = {k: i for i, k in enumerate(self.states)}
        self.initial = self.index[(0, 1, 0) if mixed else (1, -1, 0)]
        ix, jx, v = [], [], []
        self.rows = []
        reflect = {
            (c, lower, s): i
            for i, ((c, lower, _), s) in enumerate(zip(self.states, self.axis))
        }
        self.reverse = []
        self.leaking = {}
        for i, state in enumerate(self.states):
            c, lower, _ = state
            self.reverse.append(
                reflect[(-c % 10, -lower % 10 if mixed else -1, -self.axis[i])]
            )
            p, adj = row(state)
            self.rows.append((p, adj))
            ix.append(i)
            jx.append(i)
            v.append(p)
            for key in adj:
                if key in self.index:
                    ix.append(i)
                    jx.append(self.index[key])
                    v.append(-9)
                else:
                    assert abs(sum(fields(key)[1])) > limit
                    self.leaking.setdefault(key, []).append(i)
        matrix = coo_matrix((v, (ix, jx))).tocsc()
        assert (matrix - matrix.T).nnz == 0
        assert (matrix - matrix[self.reverse, :][:, self.reverse]).nnz == 0
        self.h = matrix / 18
        self.s = np.array(self.axis)

    def apply18(self, x):
        """Integer matrix in the interval, followed by all exterior leaks."""
        return [
            p * v - 9 * sum(x[self.index[t]] for t in adj if t in self.index)
            for (p, adj), v in zip(self.rows, x)
        ] + [-9 * sum(x[i] for i in idx) for idx in self.leaking.values()]
