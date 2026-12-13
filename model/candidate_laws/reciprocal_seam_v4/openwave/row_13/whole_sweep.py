"""Eight-count return of the mobile three tags with all singlet cuts rejected."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import gcd, isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye

from . import whole_move as a

s = a.s
Q = 2**30
F = 2**54
PI = 3141592653589793238 * F // 10**18


@lru_cache(maxsize=1)
def signs():
    """Integer orthogonal basis of the 90 words, three-even ray first."""
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    swaps = []
    for k in range(5):
        swaps.append(
            [words.index(w[:k] + w[k : k + 2][::-1] + w[k + 2 :]) for w in words]
        )

    def alt(i, j, k):
        return (j - i) * (k - i) * (k - j) // 2

    def det(w, subset):
        return alt(*(w[j] for j in subset)) * alt(
            *(w[j] for j in range(6) if j not in subset)
        )

    cols = [
        np.array([det(w, (0, *pair)) for w in words], dtype=np.int64)
        for pair in combinations(range(1, 6), 2)
    ]
    ray = cols[5].copy()
    for k in (0, 2, 4):
        ray += ray[swaps[k]]
    assert ray.any()
    basis = []
    for v in [ray, *cols]:
        for b in basis:
            v = (b @ b) * v - (v @ b) * b
            v //= gcd(*v) or 1
            assert abs(v).max() < 100
        if v.any():
            basis.append(v)
    z = np.column_stack(basis)
    n = (z * z).sum(0)
    assert len(n) == 5 and np.array_equal(z.T @ z, np.diag(n))
    common = int(np.lcm.reduce(n))
    assert common < 10**8
    out = []
    for p in swaps:
        m = z.T @ z[p]
        # Exact invariance of the five-dimensional span under each swap.
        assert np.array_equal((z * (common // n)) @ m, z[p] * common)

        # The entries are m_ij / sqrt(n_i n_j). Round towards zero.
        y = np.empty((5, 5), dtype=object)
        for i, j in np.ndindex((5, 5)):
            v = int(m[i, j])
            y[i, j] = (1 if v >= 0 else -1) * isqrt((v * F) ** 2 // int(n[i] * n[j]))
        out.append(y)
    return out


@lru_cache(maxsize=None)
def turn(left, right=-1, rank=-1):
    """Joint active block, or scalar wait. Electric entries are squared fluxes."""
    if rank >= 0:
        swap = signs()[rank]
    elif right >= 0:
        swap = np.array([[0, F], [F, 0]], dtype=object)
    else:
        swap = np.array([[F]], dtype=object)
    identity = F * np.eye(len(swap), dtype=object)
    h = PI * (identity - swap) // (4 * F) + left * identity // 108
    if right >= 0:
        h[1, 1] = PI // 4 + right * F // 108
    assert np.max(np.abs(h).sum(1)) <= 4 * F
    x, y = identity, 0 * identity
    for j in range(36, 0, -1):
        x, y = identity + h @ y // (F * j), (-h @ x) // (F * j)
    return tuple((v // (F // Q)).astype(np.int64) for v in (x, y))


def guide(name):
    """All layouts, in the same order as the uncompressed native releases."""
    minority = 4 if name == "N" else 5
    majority = 9 - minority
    rows = []
    for hole in range(10):
        rest = sorted(set(range(10)) - {hole})
        for m in rest:
            for i, j in combinations(sorted(set(rest) - {m}), 2):
                v = [1] * 10
                v[hole], v[m], v[i], v[j] = 0, minority, majority, majority
                rows.append(v)
    w = np.array(sorted(rows))
    codes = 6 ** np.arange(9, -1, -1)
    u = w @ codes
    assert len(u) == 2520 and (np.diff(u) > 0).all()
    field = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], axis=1) - (
        3 if name == "P" else 0
    )
    assert not field[:, -1].any() and abs(field).max() <= 6
    return w, codes, u, field


def select(w):
    triples = w[w != 0].reshape(-1, 3, 3)
    edge, layout, _, _ = a.cuts.masks(w)
    minority = 4 if (w[0] == 4).sum() == 1 else 5
    order = (triples == minority).any(2)
    blocks = [np.flatnonzero(edge & layout & label) for label in order.T]
    assert all(len(block) == 120 for block in blocks)
    idx = np.concatenate(blocks)
    return 5 * idx


def layer(data, links):
    """One joint visit as a wait and disjoint native contact blocks."""
    w, codes, u, field = data
    costs = (field**2).copy()
    costs[:, links] = 0
    wait = [turn(int(e)) for e in costs.sum(1)]
    n = 5 * len(w)
    index = np.arange(n)
    yield tuple(
        csr_matrix(
            (np.repeat([b[r].item() for b in wait], 5), (index, index)), shape=(n, n)
        )
        for r in range(2)
    )
    for k in links:
        perm = u + (w[:, k + 1] - w[:, k]) * (codes[k] - codes[k + 1])
        other = u.searchsorted(perm)
        assert np.array_equal(u[other], perm)
        values = [[], []]
        rows, cols = [], []
        for i, j in enumerate(other):
            if j < i:
                continue
            left = int(field[i, k] ** 2)
            if i != j:
                b = turn(left, int(field[j, k] ** 2))
                places = [5 * i, 5 * j]
                size = 5
            elif w[i, k] == 1:
                b = turn(left, rank=int((w[i, :k] == 1).sum()))
                places = list(range(5 * i, 5 * i + 5))
                size = 1
            else:
                b = turn(left)
                places = [5 * i]
                size = 5
            for t, r in enumerate(places):
                for v, c in enumerate(places):
                    rows.extend(range(r, r + size))
                    cols.extend(range(c, c + size))
                    for d in range(2):
                        values[d].extend([b[d][t, v]] * size)
        yield tuple(csr_matrix((z, (rows, cols)), shape=(n, n)) for z in values)


def adj(m):
    return m[0].T.tocsr(), -m[1].T.tocsr()


def bounded(m, axis):
    # Bound every complex row or column length by 2 before every int64 dot.
    x, y = m
    assert max(x.shape) <= 12600
    assert x.dtype == y.dtype == np.int64
    lengths = 0
    for a0 in m:
        b = a0.copy()
        assert np.max(abs(b.data), initial=0) <= 2 * Q
        b.data = ((abs(b.data) + 4095) // 4096) ** 2
        lengths = lengths + np.asarray(b.sum(axis=axis))
    assert lengths.max() <= (2 * Q // 4096) ** 2


def mul(x, y):
    bounded(x, 1)
    bounded(y, 0)
    r, i = x
    a0, b = y
    z = (r @ a0 - i @ b, r @ b + i @ a0)
    for t in z:
        t.data //= Q
        t.eliminate_zeros()
    return z


def branch(m, cols):
    return tuple(z[cols, :][:, cols] for z in m)


def apply(layers, x):
    for layer0 in layers:
        for step in layer0:
            x = mul(step, x)
    return x


def certify(m, value, lower=False):
    """Prove a bound on squared singular values by an integer Gram witness."""
    x, y = mul(adj(m), m)
    sign = 1 if lower else -1
    x = sign * (
        x - eye(x.shape[0], dtype=np.int64, format="csr") * (value * Q // 10000)
    )
    y = sign * y
    r = np.linalg.cholesky((x.toarray() + 1j * y.toarray()) / Q)
    root = tuple(csr_matrix(np.rint(t * Q).astype(np.int64)) for t in (r.real, r.imag))
    f = mul(root, adj(root))
    err = abs(x - f[0]) + abs(y - f[1])
    assert max(err.sum(axis=i).max() for i in (0, 1)) < Q // 100000


def dense(m):
    return (m[0].toarray() + 1j * m[1].toarray()) / Q


def maxima(m):
    return round(float(np.linalg.norm(dense(m), 2) ** 2), 7)


def check_case(data, offset, steps, idx, upper, single):
    seq = steps[offset:] + steps[:offset]
    start = eye(12600, dtype=np.int64, format="csr")[:, idx] * Q
    initial = (start, start * 0)
    forward = apply(seq, initial)
    backward = apply([[adj(t) for t in row[::-1]] for row in seq[::-1]], initial)
    free = mul(adj(backward), forward)
    once = tuple(t[idx] for t in forward)
    twice = mul(once, once)
    certify(free, upper)
    certify(once, 683, lower=True)
    certify(twice, 3915)
    if offset in (0, 3):
        certify(once, 8230)
    # Repeat the test after *every* visit, retaining each ordered tag.
    route = single[offset:] + single[:offset]
    all_orders = route[0]
    for step in route[1:]:
        all_orders = mul(step, all_orders)
    certify(all_orders, 683, lower=True)
    certify(mul(all_orders, all_orders), 3915)
    reverse = []
    for j in range(3):
        sub = slice(120 * j, 120 * (j + 1))
        read = branch(route[0], sub)
        for step in route[1:]:
            read = mul(branch(step, sub), read)
        for b in (branch(once, sub), read):
            certify(b, 663, lower=True)
            certify(mul(b, b), 3790)
        if offset == 3:
            hole = (data[0][idx[sub] // 5] == 0).argmax(1)
            for pos in (4, 5):
                q = tuple(t[hole == 9 - pos, :][:, hole == pos] for t in read)
                assert q[0].shape == (12, 12)
                certify(q, 170, lower=True)
                certify(q, 1175)
                bounds = np.linalg.eigvalsh(dense(q).conj().T @ dense(q))
                reverse.append([round(float(v), 7) for v in (bounds[0], bounds[-1])])
    out = dict(one=maxima(once), twice=maxima(twice), free=maxima(free))
    if reverse:
        out["reverse"] = reverse
    return out


def read(mounted=False):
    chart = s.wiring(mounted)
    raw = Path(a.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    assert all(old[k] == v for k, v in chart.items())
    results = dict(**chart, companion=old["companion"], source=sha256(raw).hexdigest())
    for name, ceiling in (("N", 6570), ("P", 6917)):
        data = guide(name)
        idx = select(data[0])
        steps = [list(layer(data, links)) for links in s.LAYERS]
        start = eye(12600, dtype=np.int64, format="csr")[:, idx] * Q
        single = [
            tuple(t[idx] for t in apply([row], (start, start * 0))) for row in steps
        ]
        results[name] = [
            check_case(data, j, steps, idx, ceiling, single) for j in range(4)
        ]
    return results


if __name__ == "__main__":
    s.p.e.cli(read, __file__)
