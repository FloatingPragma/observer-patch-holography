"""An opening-sign test at separated corners and their internal electric contacts."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison import candidate
from ...unison_loom import reader

WEIGHTS = {
    1: ([0, 1, 2, 2, 0, -1, -2, -2, -1, 0, 1, 1],
        [0, 0, 1, 2, 2, 1, 0, -1, -2, -1, 0, 1]),
    2: ([0, 0, 0, 1, 1, 2, 1, 0, -2, -2, -2, -1],
        [0, 0, 0, 0, 1, 2, 2, 2, 0, -1, -2, -2]),
    3: ([0, 0, 0, 0, 0, 1, 1, 2, 1, 0, -2, -2],
        [0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 0, -1]),
}
ALPHA = .0005


def choose(power, distance, d):
    """Fixed greedy search on layout alone. Retain the first winner of ties."""
    squares = power**2
    best = -1
    rng = np.random.default_rng(1285+d)
    for _ in range(96):
        mark = np.zeros(len(power), bool)
        eligible = np.ones(power.shape[1], bool)
        total = np.zeros(power.shape[1])
        for k in rng.permutation(len(power)):
            keep = eligible & (distance[k] >= d)
            if squares[k, keep].sum() > total[eligible & ~keep].sum():
                mark[k] = True
                eligible = keep
                total += squares[k]
        retained = total[eligible].sum()
        if retained > best:
            best, winner = retained, mark
    return winner


@dataclass(frozen=True)
class Design:
    distance: int
    corners: np.ndarray
    sources: np.ndarray
    edges: np.ndarray
    kernel: np.ndarray
    response: np.ndarray

    @classmethod
    def from_chart(cls, chart, d, sources=None):
        turn = chart.turn
        ends = np.nonzero(turn.T)[1].reshape(-1, 2)
        adjacency = -turn@turn.T
        np.fill_diagonal(adjacency, 0.)
        dist = shortest_path(csr_matrix(abs(adjacency)), unweighted=True)
        distance = dist[:, ends].min(axis=2)
        paths = (np.linalg.matrix_power(adjacency, d)@turn)*(distance == d)
        if sources is None:
            subset = choose(paths, distance, d)
            s = np.flatnonzero(distance[subset].min(axis=0) == d)
        else:
            s = sources
            subset = distance[:, s].min(axis=1) == d
        r = np.flatnonzero(subset)
        j = np.flatnonzero(subset[ends].all(axis=1))
        force = -2*turn[np.ix_(r, j)]/abs(turn[r]).sum(axis=1, keepdims=True)
        return cls(d, r, s, j, paths[np.ix_(r, s)], force)

    def readings(self, z, even, tape):
        w = np.sin(z[self.sources])*even[self.sources]
        loops = tape['rate'][:12, self.corners, 1::2]@np.array([.4, -.6])
        electric = tape['close'][:12, self.edges].copy()
        electric[:-1] = (electric[:-1]+.5*(tape['lo'][1:12, self.edges]
                                           + tape['hi'][1:12, self.edges]))/2
        return w, loops, electric

    def contributions(self, z, even, tape):
        """One column per sign, summed over all times and both ends of each edge."""
        d = self.distance
        a, b = WEIGHTS[d]
        w, loops, electric = self.readings(z, even, tape)
        y = electric@self.response.T
        rows = np.stack((a@loops, b@y, loops[d-1], y[d-1]))
        return (rows@self.kernel)*w


def first(info, tape):
    """Use only the first comparisons. Audit the load invariance in both orders."""
    if set(tape) != {'lo', 'hi', 'rate', 'close'}:
        raise ValueError('require the standard unpulsed experiment')
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12.)
    if not np.all(abs(z) > 0):
        raise ValueError('missing comparator or tie')
    grid = reader.layout(info)
    code = sphere._codes(info).reshape(grid.n, -1, 3)[:, 0]
    low = code[grid.pair[:, 0], grid.slot[:, 0]]
    even = (low//27 + low//9 % 3) % 2 == 0
    visits, pairs, order, _, _ = candidate.appointments(info)
    reversed_coins = ((z > 0) ^ even).astype(np.uint8)
    for rev in (False, True):
        layers = sphere._layers(pairs, visits, rev)
        loads = np.array(info['initial_loads'], dtype=np.uint8)
        np.testing.assert_array_equal(sphere._pass(loads, layers, reversed_coins[order]), code)
    return z, even


def bound_signs(values, control):
    total = float(values.sum())
    norm2 = float(np.sum(values**2))
    if not norm2:
        return dict(total=total, norm2=norm2, z=None, bound=None)
    z = total/np.sqrt(norm2)
    tail = 2*np.exp(-z*z/2) if control else np.exp(-max(z, 0.)**2/2)
    return dict(total=total, norm2=norm2, z=float(z), bound=float(min(1., tail)))


def report(design, cases, n):
    results = dict(corners=design.corners.tolist(), sources=design.sources.tolist(),
                   edges=design.edges.tolist(), used=len(cases), excluded=n-len(cases))
    if not cases:
        return results
    results['eligible'] = sum(count for count, _ in cases)
    merged = np.concatenate([values for _, values in cases], axis=1)
    for k, key in enumerate(('loop', 'electric', 'early_loop', 'early_electric')):
        results[key] = bound_signs(merged[k], k >= 2)
    return results
