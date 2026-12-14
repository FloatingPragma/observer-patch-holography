"""An exact commuting interpolation of the v4 five- and six-holder colour sweeps."""

import json
from itertools import permutations
from math import comb, lcm
from pathlib import Path

import numpy as np

from . import six_radii as s


def traced(n):
    """Unnormalised double pass. Expand in x=u-1/2."""
    basis = list(permutations(range(n)))
    index = {v: i for i, v in enumerate(basis)}
    terms = {tuple(range(n + 1)): np.array([1 + 0j])}
    for direction in (1, -1):
        for j in range(n)[::direction]:
            h = (1 + direction * (-1) ** (n + j)) // 2
            nxt = {}
            for word, p in terms.items():
                moved = list(word)
                moved[j], moved[n] = moved[n], moved[j]
                for new, a in (
                    (tuple(moved), np.r_[p, 0]),
                    (word, 1j * (h * np.r_[p, 0] + np.r_[0, p])),
                ):
                    nxt[new] = nxt.get(new, 0) + a
            terms = nxt
    t = np.zeros((2 * n + 1, len(basis)), complex)
    for word, p in terms.items():
        w = tuple(word[n] if a == n else a for a in word[:n])
        t[:, index[w]] += (3 if word[n] == n else 1) * p
    return t, basis


def table(basis):
    """Multiplication by the first permutation on the left."""
    index = {v: i for i, v in enumerate(basis)}
    return np.array([[index[tuple(y[k] for k in x)] for y in basis] for x in basis])


def products(t, basis):
    assert (abs(t.real) + abs(t.imag)).sum() < 100000
    mul = table(basis)
    inverse = np.argmin(mul, axis=1)
    adj = t[:, inverse].conj()
    cols = mul[inverse]
    # t or adjoint, multiplied on the right by a coefficient of t.
    m = len(t)
    pair = np.array([np.vstack([t, adj]) @ r[cols] for r in t]).transpose(1, 0, 2)
    assert np.array_equal(pair[:m], pair[:m].transpose(1, 0, 2))
    assert np.array_equal(pair[m:], pair[m:].swapaxes(0, 1).conj()[:, :, inverse])
    assert np.array_equal(
        pair[m:], np.array([t @ r[cols] for r in adj]).transpose(1, 0, 2).swapaxes(0, 1)
    )
    return pair[m:], mul, inverse


def cprod(a, b):
    return np.array(
        [
            sum(
                a[j] * b[k - j]
                for j in range(max(0, k - len(b) + 1), min(len(a), k + 1))
            )
            for k in range(len(a) + len(b) - 1)
        ]
    )


def numerator(pair):
    m = len(pair)
    g = np.zeros((2 * m - 1, pair.shape[-1]), complex)
    e = np.zeros_like(g)[:-1]
    for j, x in enumerate(pair):
        g[j : j + m] += x
        e[j : j + m - 1] += 1j * x[1:] * np.arange(1, m)[:, None]
    # Twice the Hermitian part of i T†T'.
    e = 2 * e - 1j * g[1:] * np.arange(1, 2 * m - 1)[:, None]
    assert L(g) < 2e7 and L(e) < 12e7
    assert (e.real % 1 == 0).all() and (e.imag % 1 == 0).all()
    return cprod(e, g.sum(1)) - cprod(g, e.sum(1))


def block(basis, n):
    labels = sorted(set(permutations([0, 0, 1, 1, 2, 2][:n])))
    look = {x: i for i, x in enumerate(labels)}
    return np.array([[look[tuple(x[k] for k in y)] for x in labels] for y in basis])


def matrices(coeff, tbl):
    out = np.zeros((len(coeff), tbl.shape[1], tbl.shape[1]), complex)
    for j, row in enumerate(tbl):
        out[:, row, np.arange(len(row))] += coeff[:, j, None]
    return out


def L(v):
    return (abs(v.real) + abs(v.imag)).sum()


def bernstein(raw):
    """Exact numerators and common denominator on x in [0, -1/2]."""
    d = len(raw) - 1
    den = lcm(*(2**j * comb(d, j) for j in range(d + 1)))
    m = np.array(
        [
            [
                (-1) ** j * comb(k, j) * (den // (2**j * comb(d, j)))
                for j in range(d + 1)
            ]
            for k in range(d + 1)
        ],
        dtype=object,
    )
    assert (raw % 1 == 0).all() and abs(raw).max() < 2**53
    return m @ raw.astype(np.int64).astype(object), den


def positive(h, basis, n):
    """Certificate of positivity off the symmetric line on balanced words."""
    assert np.all(h.sum(1) == 0)
    tables = block(basis, n)
    size = tables.shape[1]
    # Round each permutation coefficient down to multiples of 1/8.
    r, den = bernstein(h.real)
    t, _ = bernstein(h.imag)
    coeff = np.asarray(r * 8 // den, float) + 1j * np.asarray(t * 8 // den, float)
    assert L(coeff) < 2**52
    # Correct rounding asymmetry by averaging the adjoint.
    z = matrices(coeff, tables) / 8
    z = (z + z.conj().transpose(0, 2, 1)) / 2
    # Integer residual of the Cholesky proposal. The projection lifts the uniform line.
    eye = np.eye(size)
    target = z + np.full((size, size), 100) - 512 * eye
    factor = 4096
    a = np.linalg.cholesky(target) * factor
    assert abs(a).max() < 2**24 and abs(target).max() < 2**26
    f, g = np.rint(a.real).astype(np.int64), np.rint(a.imag).astype(np.int64)
    ft, gt = f.transpose(0, 2, 1), g.transpose(0, 2, 1)
    re = (target.real * factor**2).astype(np.int64) - (f @ ft + g @ gt)
    im = (target.imag * factor**2).astype(np.int64) - (g @ ft - f @ gt)
    assert max(abs(re).max(), abs(im).max()) < 256 * factor**2
    assert (abs(re) + abs(im)).sum(axis=2).max() < 256 * factor**2


def endpoint(t, mul, inv, basis):
    """Compare to the enrolled sweep and each term of the local energy."""
    n = len(basis[0])
    ident = np.eye(len(basis), dtype=complex)[0]

    def times(a, b):
        return sum((a[i] * b[mul[inv[i]]] for i in np.flatnonzero(a)), np.zeros_like(b))

    p = []
    for j in range(n - 1):
        v = list(basis[0])
        v[j], v[j + 1] = v[j + 1], v[j]
        x = ident.copy()
        x[basis.index(tuple(v))] = -1
        p.append(x / 2)
    turns = ident - (1 + 1j) * np.array(p)
    start = 1 - n % 2
    f = ident.copy()
    for h in (start, 1 - start):
        for r in turns[h::2]:
            f = times(r, f)
    q = 2 * (p[0] + p[-1])
    for j in range(1, n - 1):
        a = j - (j - start) % 2
        b = 2 * j - 1 - a
        q += p[a] + 2 * times(turns[a, inv].conj(), times(p[b], turns[a]))
    zero = np.array([(-0.5) ** j for j in range(len(t))]) @ t
    assert zero[0] != 0 and not zero[1:].any()
    c = t.sum(1)
    assert c[0] != 0 and np.array_equal(t[0], c[0] * f)
    assert np.array_equal(t[1], c[1] * f - 1j * c[0] * times(f, q))
    # Check the blank never vanishes.
    scalar = np.convolve(c, c.conj())
    assert not scalar.imag.any()
    r, d = bernstein(scalar.real)
    assert min(r) > 80 * d


def fringe(t, basis):
    w = np.array([1, -1, -1, 1, 1, -1])
    images = np.array([w[list(v)] for v in basis])
    modes = t @ images
    assert np.array_equal(modes, modes[:, 0, None] * w)
    z = np.convolve(modes[:, 0], t.sum(1).conj())
    assert min(bernstein(z.real)[0]) >= 0 and max(bernstein(z.imag)[0]) <= 0
    assert z[0].real == 0 and z[0].imag < 0
    f = s.B @ s.A
    assert np.array_equal(f @ w, -1j * w)
    full = np.eye(6)[[2, 0, 4, 1, 5, 3]]

    def hits(v, g):
        out = []
        for _ in range(5):
            rate = abs(v[0]) ** 2
            assert abs(rate - round(rate)) < 1e-12
            out.append(round(rate))
            v = g @ v
        return out

    assert hits(w + 1, f) == [4, 2, 0, 2, 4]
    assert hits(w + 1, full) == [4, 0, 4, 0, 4]
    assert hits(w, f) == hits(np.ones(6), f) == [1] * 5
    return dict(
        record_counts=[0, 2, 4, 6, 8],
        hit_denominator=12,
        coherent=hits(w + 1, f),
        full_exchange=hits(w + 1, full),
        incoherent=[2] * 5,
    )


def verify(n):
    t, basis = traced(n)
    pair, mul, inv = products(t, basis)
    endpoint(t, mul, inv, basis)
    h = numerator(pair)
    assert np.array_equal(h, h[:, inv].conj())
    positive(h, basis, n)
    return dict(
        holders=n,
        permutations=len(basis),
        balanced_words=block(basis, n).shape[1],
        bernstein_count=len(h),
        detector=fringe(t, basis) if n == 6 else None,
    )


def read():
    return dict(
        chart=s.chart(), guides=[verify(n) for n in (5, 6)], physical_clock=None
    )


OUT = Path(__file__).with_suffix(".json")
if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
