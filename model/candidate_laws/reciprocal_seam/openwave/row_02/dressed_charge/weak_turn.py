"""Compare reversed orders of two half turns on the priced weak doublet."""
from functools import cache
from itertools import combinations
import json

import numpy as np

from . import orbital_field as f

N = 2**30
I = np.eye(4)
PAIR = np.eye(16)


@cache
def group():
    g = f.cur.ob.marker.geometry()[1][::2]
    h = [j for j, p in enumerate(g) if f.cur.ob.character(p) == 0]
    return g, [(a, b) for a, b in combinations(h, 2)
               if np.array_equal(g[a][g[b]], g[b][g[a]])]


def charged_turn(v, p):
    index = {x: j for j, x in enumerate(f.weak.WORDS)}
    out = [index[p[i], *sorted((p[j], p[k]))] for i, j, k in f.weak.WORDS]
    return v[np.argsort(out)]


def fast(v, axis):
    if len(v) == 660:
        bins = f.weak.signs(axis, v)
        return v.conj().T@(2*(bins[1]+bins[2])-v)
    return v.conj().T@(2*f.cur.ob.readout(axis, [1, 2], v)-v)


@cache
def instruments():
    charged = f.states("doublet")
    # Two indistinguishable neutral uppers in the symmetric two-position code.
    neutral = f.states(-1)
    t = [fast(charged, x) for x in range(12)]
    other = [fast(neutral, x) for x in range(12)]
    bridge = (PAIR+sum(np.kron(a, b) for a, b in zip(t, other, strict=True))/4)/2
    rot = np.array([charged.conj().T@charged_turn(charged, p) for p in group()[0]])
    return rot, t, bridge


def bright(a, b):
    """Unpolarized input. The tests check the effect on all inputs."""
    return float(np.linalg.norm(a+b)**2/(4*len(a)))


def probabilities(i, j, axis):
    rot, t, bridge = instruments()
    a, b = rot[i], rot[j]
    fixed = np.kron(a, I)
    moved = bridge@np.kron(b, I)@bridge
    moved_both = bridge@fixed@bridge
    # Compare a coherent midpoint sign, a sign measurement and no intervention.
    tag = t[axis]
    copies = [(I+tag)/2, (I-tag)/2]
    marked = sum(bright(a@p@b, b@p@a) for p in copies)
    return [bright(a@b, b@a), bright(a@tag@b, b@tag@a), marked,
            bright(fixed@moved, moved@fixed), bright(moved_both@moved, moved@moved_both)]


def run():
    rng = np.random.default_rng(79044661258012)
    def bank(i, j, x):
        accepted = rng.binomial(N, 11*(1-1/np.sqrt(2))/384, size=5)
        p = np.array(probabilities(i, j, x))
        if p.min() < -1e-12 or p.max() > 1+1e-12:
            raise ArithmeticError("Invalid fringe")
        hits = rng.binomial(accepted, np.clip(p, 0, 1))
        return dict(rotations=[i, j], axis=x, accepted=accepted.tolist(), bright=hits.tolist())

    return dict(attempts=N,
                settings=["plain", "reflect", "record", "separate", "together"],
                counts=[bank(i, j, x) for i, j in group()[1] for x in range(12)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
