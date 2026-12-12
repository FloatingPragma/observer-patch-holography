"""Undriven transfer of the charged angular column with the double free to recoil."""

import argparse
from dataclasses import dataclass
import json
from math import log, sqrt

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.special import jv, betaincinv

from . import weak_ports as ports

p, t, w = ports.p, ports.t, ports.w
SEED = 79044661258069
N = 35
CELL = tuple(w.ob.marker.frame_turns.CELL_SEAMS)
LINKS = ((0, 24), (26, 27), (29, 30), (32, 20), (8, 33), (14, 34))
EDGES = (tuple((a+o, b+o) for o in (0, 12) for a, b in CELL)
         + tuple((i, i+1) for i in (24, 25, 27, 28, 30, 31)) + LINKS)
BEARINGS = ((t.Z, (3, 8, 1)), (1553752664, (2, 10, 0)), (1553752688, (3, 2, 10)))
PATH = p.PATHS[0]
CUTS = (*zip(PATH, PATH[1:]), (t.R, 1553752998), (p.T, 1553752968))
WAITS = (32, 64)


def verify(fetch):
    """Both copies of every external link, including the two internal relays."""
    ports.verify(fetch)
    get = t.m.passage.verified_owners(fetch)
    rows = (48693952, 48693949, 48693617, 48693641, 48693597)
    slots = ((0, 3), (1, 2), (0, 3), (10, 8))
    for k, (left, right) in enumerate(slots):
        a, peers, x, rev, z, _ = get(rows[k])
        i = x.index(left)
        j = rev[i]
        b, others, y, back, q, _ = get(peers[i])
        if ((a, b) != CUTS[k] or peers[i] != rows[k+1] or y[j] != right or
                others[j] != rows[k] or back[j] != i or not (z[7] >> i & q[7] >> j & 1)):
            raise ValueError("Check path and reverse")
    return True


def preset():
    """Opposite half circulations at equal total price, in thirds of charge."""
    g = p.g
    _, pairs, d, c, lift = g.graph()
    q = g.opening(False)+d*g.write(t.ROUTE)
    kick = g.write(PATH)
    start = lift*q[:-1, :]
    extra = start+kick-lift*(q+d*kick)[:-1, :]
    initial = start-extra/2
    if d*initial != q or c.T*(2*initial+kick) != 0*c.T*kick:
        raise ArithmeticError("Unexpected opening")
    if any(4*e.dot(e) != 315 for e in (initial, initial+kick)):
        raise ArithmeticError("Check both 35/16 prices")
    return np.array([float(initial[pairs.index(tuple(sorted((a, b))))])*(1 if a < b else -1)
                     for a, b in CUTS])


def shift(words, *, third=False):
    """Total negative change downstream of each cut, in thirds."""
    sides = np.zeros((N+2, 8) if third else (N, 6), np.int8)
    for i in range(4):
        sides[12:24, i] = 1
        sides[24+3*i:33, i] = 1
        sides[34, i] = 1
    sides[33, 4] = sides[34, 5] = 1
    if third:
        sides[35, 6] = sides[36, 7] = 1
        sides[36, :4] = 1
    counts = sides[words[:, 1:]].sum(axis=1, dtype=np.int16)
    counts[:, :4] -= 1
    return 3*counts


def changes(words):
    x = shift(words)
    return (x*(x+2*preset())).sum(axis=1)/36


def space(size=N):
    """Distinct U, L, L, D placements. L order is unobservable."""
    u, l, r, d = np.indices((size,)*4, dtype=np.int8)
    ok = (l < r) & (u != l) & (u != r) & (d != l) & (d != r) & (d != u)
    words = np.stack([m[ok] for m in (u, l, r, d)], axis=1)
    index = np.full((size,)*4, -1, dtype=np.int32)
    index[tuple(words.T)] = np.arange(len(words))
    index[tuple(words[:, [0, 2, 1, 3]].T)] = np.arange(len(words))
    return words, index


def sectors(words, index, compressed):
    """Optionally retain only the sector even under both local reflections."""
    identity = np.arange(len(words))
    if not compressed:
        return identity, identity, np.ones(len(words), int)

    def reflection(side):
        r, = [m for m in ports.fix(ports.ENDS[side][2]) if any(m != np.arange(12))]
        s = np.arange(N, dtype=np.int8)
        s[12*side:12*(side+1)] = r+12*side
        return index[tuple(s[words].T)]

    a, b = reflection(0), reflection(1)
    return np.unique(np.minimum.reduce((identity, a, b, a[b])),
                     return_inverse=True, return_counts=True)


def exchange(words, index, rep, orbit, pop, edges=EDGES):
    rows, cols = [], []
    for i, j in edges:
        perm = np.arange(len(index), dtype=np.int8)
        perm[i], perm[j] = j, i
        dst = index[tuple(perm[words].T)]
        take = np.flatnonzero(dst != rep).astype(np.int32)
        rows.append(take)
        cols.append(orbit[dst[take]].astype(np.int32))
    a, b = np.concatenate(rows), np.concatenate(cols)
    degree = np.bincount(a, minlength=len(words))
    h = coo_matrix((-.5*np.sqrt(pop[a]/pop[b]), (a, b)), shape=(len(words),)*2).tocsr()
    h.setdiag(h.diagonal()+degree*.5)
    if degree.max() > 24 or (h-h.T).nnz:
        raise ArithmeticError("Check exchange bound and orbit normalization")
    return h


@dataclass
class Release:
    words: np.ndarray
    index: np.ndarray
    orbit: np.ndarray
    pop: np.ndarray
    energy: np.ndarray
    kinetic: csr_matrix

    def positions(self, side):
        triples = (np.array(w.WORDS)+side*12).T[:, :, None]
        doubles = np.arange(12)[None, :]+(1-side)*12
        return self.orbit[self.index[tuple(triples)+(doubles,)]]

    def vector(self, side, word):
        basis = t.delivery.f.star.basis()
        v = basis@basis[w.WORDS.index(word)]
        v /= np.linalg.norm(v)
        pos = self.positions(side)
        a = v[:, None]/np.sqrt(12*self.pop[pos])
        return np.bincount(pos.ravel(), a.ravel(), minlength=len(self.words))


def book(compressed):
    words, index = space()
    rep, orbit, pop = sectors(words, index, compressed)
    selected = words[rep]
    h = exchange(selected, index, rep, orbit, pop)
    return Release(selected, index, orbit, pop, changes(selected), h)


def propagate(b, vec, priced=True, waits=WAITS):
    """Real Chebyshev recurrence. Only the common final phase is omitted."""
    h = b.kinetic.copy()
    price = b.energy if priced else np.zeros(len(vec))
    if price.min() < -2 or price.max() > 2:
        raise ArithmeticError("Check spectral enclosure")
    # Full matrix in [-2,26], hence centre 12 and radius 14.
    h.setdiag(h.diagonal()+price-12)
    h.data /= 14
    z = 14*np.asarray(waits)
    k = np.arange(2*max(z)+65)
    coeff = 2*(-1j)**(k[:, None] % 4)*jv(k[:, None], z)
    coeff[0] /= 2
    out = np.zeros((len(z), len(vec)), complex)
    a, r = vec, h@vec
    for weights in coeff:
        for i, c in enumerate(weights):
            if abs(c) > 1e-18:
                out[i] += c*a
        a, r = r, 2*(h@r)-a
    return out


def statistics(rng, probability):
    """Exact binomial limits conditional on the actual successful openings."""
    rate, blocks = p.source(True)
    def accepted():
        return int(rng.binomial(p.STARTS, rate*10/12*6/12, blocks).sum())
    n = accepted()
    y = int(rng.binomial(n, probability))
    tail = .01/8192
    lo = float(betaincinv(y, n-y+1, tail)) if y else 0.
    hi = float(betaincinv(y+1, n-y, 1-tail)) if y < n else 1.
    return dict(counts=[blocks*p.STARTS-n, n-y, y], interval=[lo, hi])


def audit(rng, b, v, priced):
    """Read the actual cut and work on separate unselected banks."""
    rate, blocks = p.source(True)
    def mean(value, span):
        n = int(rng.binomial(p.STARTS, rate*10/12*6/12, blocks).sum())
        y = int(rng.binomial(n, value))
        d = span*(sqrt(log(8192/.01)/(2*n))+1e-9)
        return dict(counts=[blocks*p.STARTS-n, n-y, y],
                    interval=[y*span/n-d, y*span/n+d])
    prob = abs(v)**2
    cut = (shift(b.words)[:, 3]/3)@prob
    work = float(b.energy@prob)
    k = float(np.vdot(v, b.kinetic@v).real)
    return dict(cut=mean((cut+1)/3, 3), field=mean((work+2)/4, 4),
                exchange=mean(k/len(EDGES), len(EDGES)), total=k+work*priced)


def comparison(b, v, word):
    """Keep the original column, change the target, or accept its entire line."""
    basis = t.delivery.f.star.basis()
    pos = b.positions(1)
    received = basis.T@(v[pos]/np.sqrt(12*b.pop[pos])).sum(axis=1)
    mirror, = [m for m in ports.fix((0, 8)) if any(m != np.arange(12))]
    twin = ports.move(word, w.ob.chamber()[2][mirror])
    a = basis[w.WORDS.index(twin)]
    return float(abs((a/np.linalg.norm(a))@received)**2), float(np.linalg.norm(received)**2)


def run(compressed=False):
    rng = np.random.default_rng(SEED)
    controls = np.random.default_rng(SEED+1)
    b = book(compressed)
    rows = []
    for word in (p.g.TRIPLE, ports.move(p.g.TRIPLE, ports.TURN)):
        x, y = b.vector(0, word), b.vector(1, word)
        for priced in (True, False):
            states = propagate(b, x, priced)
            row = dict(word=word, priced=priced, samples=[])
            if not compressed:
                row["start"] = audit(rng, b, x, priced)
            for wait, v in zip(WAITS, states, strict=True):
                if abs(np.linalg.norm(v)-np.linalg.norm(x)) > 1e-10:
                    raise ArithmeticError("Lost probability")
                hit = float(abs(y@v)**2)
                record = dict(wait=wait, probability=hit, observed=statistics(rng, hit))
                for name, prob in zip(("twin", "line"), comparison(b, v, word), strict=True):
                    record[name] = dict(probability=prob, observed=statistics(controls, prob))
                if not compressed:
                    record["work"] = audit(rng, b, v, priced)
                    if abs(record["work"]["total"]-row["start"]["total"]) > 1e-9:
                        raise ArithmeticError("Energy balance")
                row["samples"].append(record)
            rows.append(row)
    return dict(seed=SEED, dimension=len(b.words), cut_origin=1, field_origin=2, records=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-public", action="store_true")
    parser.add_argument("--compressed", action="store_true")
    args = parser.parse_args()
    if args.verify_public:
        verify(t.m.gp.fetch_public)
    print(json.dumps(run(args.compressed), allow_nan=False, indent=2))
