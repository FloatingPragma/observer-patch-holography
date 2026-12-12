"""Exact lower bound in the four-dimensional rotation type with arbitrary spectators."""

from itertools import combinations, permutations
from math import factorial, prod

import numpy as np
from sympy import Matrix, Poly, Symbol, eye

from model.executable_model.carrier import CELL_SEAMS
from . import weak_orbital as w


# On the charged inventory, C sums (I - swap) over all 66 pairs.
ROOTS = (0, 12, 22, 24, 30, 33, 36, 40, 42, 44, 45, 48, 50, 52, 54, 56, 57, 60)
WHEEL = (0, 20, 25, 40, 45, 60, 80, 105, 120, 125, 160, 180, 225, 240, 245,
         300, 320, 400, 500)


def polynomial(action, roots, columns):
    """Use Python integers throughout the long products."""
    a, v = action.astype(object), columns.astype(object)
    for r in roots:
        v = a@v-r*v
    return v


def regular(n, edges):
    words = list(permutations(range(n)))
    index = {x: i for i, x in enumerate(words)}
    out = np.zeros((len(words), len(words)), dtype=np.int64)
    for i, word in enumerate(words):
        for j, k, weight in edges:
            target = list(word)
            target[j], target[k] = target[k], target[j]
            out[i, i] += weight
            out[i, index[tuple(target)]] -= weight
    return out


def comparison():
    """Positive local inequalities on a pentagon with its centre and on a path."""
    ring = regular(6, [(i, (i+1) % 5, 1) for i in range(5)]
                   + [(i, (i+2) % 5, -1) for i in range(5)])
    star = regular(6, [(i, 5, 1) for i in range(5)])
    assert np.array_equal(star@ring, ring@star)
    test = 5*(star@star)-ring@ring
    assert not polynomial(test, WHEEL, np.eye(len(test), dtype=int)[0]).any()
    path = regular(3, [(0, 1, 6), (1, 2, 3), (0, 2, -2)])
    assert np.array_equal(path@path, 14*path)


def inventory():
    """List the full port words, with V,U,L,D coded as 0,1,2,3."""
    fills = np.array(list(combinations(range(9), 5)))
    words = np.zeros((len(w.WORDS), len(fills), 12), dtype=np.int8)
    for block, triple in zip(words, w.WORDS, strict=True):
        block[:, triple] = (1, 2, 2)
        rest = np.setdiff1d(np.arange(12), triple)
        block[np.arange(len(fills))[:, None], rest[fills]] = 3
    return words.reshape(-1, 12)


def complete():
    """Restrict C to functions constant on orbits fixing the first word."""
    words = inventory()
    counts = np.column_stack([(words[:, words[0] == i] == j).sum(axis=1)
                              for i in range(4) for j in range(4)])
    _, reps, orbit = np.unique(counts, axis=0, return_index=True, return_inverse=True)
    key = 4**np.arange(12, dtype=np.int64)
    raw = words@key
    order = raw.argsort()
    keys = raw[order]
    assert len(keys) == 83160 and np.all(np.diff(keys) > 0)
    cost = 66*np.eye(len(reps), dtype=int)
    for i, j in combinations(range(12), 2):
        target = raw[reps]+(words[reps, j]-words[reps, i])*(key[i]-key[j])
        idx = order[np.searchsorted(keys, target)]
        assert np.array_equal(raw[idx], target)
        cost[np.arange(len(reps)), orbit[idx]] -= 1
    e = np.eye(len(reps), dtype=int)[orbit[0]]
    return cost, words[reps], e


def match(words, base, n):
    """Count permutations taking base to each word and preserving a chosen sample."""
    m = np.bincount(base)
    out = np.zeros(len(words), dtype=np.int64)
    for sample in combinations(range(12), n):
        z, t = words[:, sample], base[list(sample)]
        k = np.bincount(t, minlength=4)
        weight = prod(map(factorial, m-k))
        # Fix each sampled site for triples. For pairs and fours preserve the set.
        if n != 3:
            z, t = np.sort(z, axis=1), np.sort(t)
            weight *= prod(map(factorial, k))
        out += weight*np.all(z == t, axis=1)
    return out


def low_columns():
    cost, words, e = complete()
    assert len(words) == 368 and not polynomial(cost, ROOTS, e).any()
    g2, g3, g4 = (match(words, words[e.argmax()], n) for n in (2, 3, 4))
    factors = {}
    for value in ROOTS:
        if value >= 40:
            continue
        roots = [r for r in ROOTS if r != value]
        data = np.column_stack([e, 18*g3+5*g4, g2])
        col, combined, pair = polynomial(cost, roots, data).T
        assert col[e.argmax()]
        gain = combined[e.argmax()]//col[e.argmax()]
        assert gain > 0 and np.array_equal(combined, gain*col)
        factors[value] = gain
        if value == 22:
            assert np.array_equal(pair, 8870400*col)
    return factors


def actions():
    group = w.ob.marker.geometry()[1][::2]
    half = next(p for p in group if w.ob.character(p) == 0)
    axes = {tuple(p) for p in group if w.ob.character(p) == 0
            and np.array_equal(p[half], half[p])}
    sub = [p for p in group if all(tuple(p[list(x)][np.argsort(p)]) in axes for x in axes)]
    assert len(group) == 60 and len(axes) == 3 and len(sub) == 12
    return group, sub


def restriction(n, group, sub):
    """Use ordered triples and unordered pairs or fours of distinct positions."""
    slots = np.array(list(permutations(range(12), 3) if n == 3 else combinations(range(12), n)))

    def code(p, words):
        out = p[words]
        if n != 3:
            out = np.sort(out, axis=1)
        return out@(12**np.arange(n))

    canonical = np.min([code(h, slots) for h in sub], axis=0)
    _, reps, orbit = np.unique(canonical, return_index=True, return_inverse=True)
    keys = code(np.arange(12), slots)
    order = keys.argsort()

    def image(p):
        moved = code(p, slots[reps])
        idx = order[np.searchsorted(keys[order], moved)]
        assert np.array_equal(keys[idx], moved)
        return orbit[idx]

    unit = np.eye(len(reps), dtype=int)
    h, c = 30*unit, 66*unit
    edges = {tuple(sorted(e)) for e in CELL_SEAMS}
    row = np.arange(len(reps))
    for i, j in combinations(range(12), 2):
        p = np.arange(12)
        p[i], p[j] = j, i
        dest = image(p)
        c[row, dest] -= 1
        if (i, j) in edges:
            h[row, dest] -= 1
    for p in group:
        h[row, image(p)] += 1
    t = Symbol("t")
    poly = Poly((7*eye(len(reps))-Matrix(h)).charpoly(t).as_expr(), t)
    low = Poly((t+3)**2-10, t)
    count = 0
    while poly.rem(low).is_zero:
        poly = poly.exquo(low)
        count += 1
    assert all(v > 0 for v in poly.all_coeffs())
    b = h-10*unit
    columns = Matrix(b@b-10*unit).nullspace()
    assert len(columns) == 2*count and all(Matrix(c)*v == 22*v for v in columns)
    return len(reps), count, poly.degree()


if __name__ == "__main__":
    comparison()
    print("Gains on the low complete-exchange sectors", low_columns())
    rotations = actions()
    for size in (2, 3, 4):
        print("Sample size, orbits, low factors, remaining degree", size, *restriction(size, *rotations))
