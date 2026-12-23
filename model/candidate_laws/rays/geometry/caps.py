"""Fixed algebraic directions and certified angular bounds. See the derivation in README."""

from itertools import combinations, product

import numpy as np
from flint import arb, ctx

BITS = 192
N = 64
with ctx.workprec(BITS):
    one = arb(1)
    rt = arb(5).sqrt()
    phi = (one + rt) / 2
    scale = (2 + 2 / rt).sqrt()
    pi = arb.pi()
    cos_sin = [((2 * pi * j / N).cos(), (2 * pi * j / N).sin()) for j in range(N)]
    cs = np.array([[float(x), float(y)] for x, y in cos_sin])


def negate(n):
    return tuple(-x for x in n)


def inner(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def solve_labels(olds, near):
    # Exact unnormalized signed coordinates. A slot 2 denotes phi.
    codes = [(u, 2 * v, 0) for u, v in product([-1, 1], repeat=2)]
    codes = [x[i:] + x[:i] for i in range(3) for x in codes]

    def positive(x, y):
        # Coefficients of 1 and phi in the raw inner product.
        a = b = 0
        for u, v in zip(x, y):
            t = u * v
            if abs(t) == 4:
                a += t // 4
                b += t // 4
            elif abs(t) == 2:
                b += t // 2
            else:
                a += t
        assert a == 0 and abs(b) == 1 or abs(a) == 2 and abs(b) == 1
        return b > 0

    label = {}

    def place(pending, free):
        if not pending:
            return True
        h = pending[0]
        for x in free:
            if all(
                ((y != negate(x) and positive(x, y)) == (j in near[h])) for j, y in label.items()
            ):
                label[h] = x
                if place(pending[1:], [u for u in free if u != x]):
                    return True
                del label[h]
        return False

    assert place(sorted(olds), codes)
    values = {-2: -phi, -1: -one, 0: arb(0), 1: one, 2: phi}
    return {i: tuple(values[t] / (2 + phi).sqrt() for t in x) for i, x in label.items()}


def normed(v):
    d = inner(v, v).sqrt()
    return tuple(x / d for x in v)


def sumvec(vs):
    return tuple(map(sum, zip(*vs)))


def calibrate(edges, points):
    adj = {i: {x for e in edges if i in e for x in e if x != i} for i in points}
    old = {i for i in points if len(adj[i]) == 5}
    assert len(old) == 12
    if len(points) == 12:
        return solve_labels(points, adj), old
    mids = {i: adj[i] & old for i in points if i not in old}
    assert len(mids) == 30 and all(len(e) == 2 for e in mids.values())
    assert len(set(map(frozenset, mids.values()))) == 30
    near = {i: set.union(*(e for e in mids.values() if i in e)) - {i} for i in old}
    assert set(map(len, near.values())) == {5}
    pos = solve_labels(old, near)
    for m, ends in mids.items():
        pos[m] = tuple(x / scale for x in sumvec([pos[j] for j in ends]))
    assert all(abs(inner(v, v) - 1) < arb("1e-45") for v in pos.values())
    return pos, old


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def mult(n, x):
    return tuple(a * n for a in x)


def normal_bound(U, G, i, inside, points, V, floor):
    u = U[i]
    r = U[min(G[i])]
    a = normed(sub(r, mult(inner(r, u), u)))
    x, y, z = u
    ax, ay, az = a
    b = (y * az - z * ay, z * ax - x * az, x * ay - y * ax)
    directions = np.array([[float(t) for t in v] for v in [a, b, u]])
    left = sorted(inside)
    right = sorted(set(points) - inside)
    ds = (V[left, None, :] - V[None, right, :]).reshape((-1, 3)) @ directions.T
    assert ds[:, 2].min() > 0
    scores = (ds[:, :2] / ds[:, 2, None]) @ cs.T
    best = np.minimum(scores, np.roll(scores, -1, axis=1)).argmax(axis=0)
    # For the whole angular sector, a positive combination of the endpoint
    # unit vectors has coefficient sum >= 1 when normalized.
    for j, index in enumerate(best):
        v, w = divmod(int(index), len(right))
        d = sub(points[left[v]], points[right[w]])
        scale = inner(u, d)
        assert scale > 0
        da = inner(d, a)
        db = inner(d, b)
        for t in (j, (j + 1) % N):
            co, si = cos_sin[t]
            assert da * co + db * si > floor * scale, (i, j, float(floor))
    return floor / (1 + floor**2).sqrt()


def spread(points, ids):
    # Arcsine of half the chord bounds the radius needed to cover a pair.
    return (
        max(
            inner(sub(points[x], points[y]), sub(points[x], points[y])).sqrt()
            for x, y in combinations(sorted(ids), 2)
        )
        / 2
    )


def triangle(points, ids):
    # Pick an informative triple and verify the intended angle by enclosure.
    pts = sorted(ids)
    floats = np.array([[float(t) for t in points[i]] for i in pts])
    triples = np.array(list(combinations(range(len(pts)), 3)))
    vals = floats[triples]
    best = (2.0, None, None)
    for z in ((1, 1, 1), (3, 3, 4), (3, 4, 3), (4, 3, 3)):
        norms = np.linalg.norm((vals * np.array(z)[None, :, None]).sum(axis=1), axis=1) / sum(z)
        k = int(norms.argmin())
        if norms[k] < best[0]:
            best = norms[k], triples[k], z
    _, ix, weights = best
    y = sumvec([mult(w, points[pts[idx]]) for idx, w in zip(ix, weights)])
    return (inner(y, y).sqrt() / sum(weights)).acos()


def upper_outside(u, outside, points, cosine):
    # At a middle face at k=3 the complement exceeds a hemisphere.
    # Averaging its three nearest exterior corners along u is stronger
    # than a width estimate for that complement.
    data = {j: inner(u, points[j]) for j in outside}
    best = max(data.values())
    selected = {j for j, x in data.items() if abs(x - best) < arb("1e-20")}
    assert len(selected) == 3
    w = mult(one / len(selected), sumvec([points[j] for j in selected]))
    h = inner(w, u)
    assert h > 0
    error = sum(abs(x) for x in sub(w, mult(h, u)))
    return (cosine * h - error).acos()


def degrees(x):
    return str(x * 180 / pi)
