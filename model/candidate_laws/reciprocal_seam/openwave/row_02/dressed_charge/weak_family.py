"""Can a common neutral receiver order charged lines by accepting their energy?"""

from functools import cache
from itertools import combinations
import json
from math import log, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import jv

from . import weak_orbital as w

SEED = 79044661258217
TRIALS = 2**62
POLES = (8, 10)
TIME = 8
GAIN = 1/8
ENERGIES = 5+np.array([-sqrt(10), -sqrt(2), sqrt(2), sqrt(10)])/2
EDGES = tuple(w.ob.marker.frame_turns.CELL_SEAMS)
ROOTS = np.exp(2j*np.pi*np.arange(5)/5)


def turn(pole):
    return next(p for p in w.ob.marker.geometry()[1][::2]
                if p[pole] == pole and np.count_nonzero(p == np.arange(12)) == 2)


def lift(p):
    return np.array([w.PAIRS.index(tuple(sorted((p[i], p[j])))) for i, j in w.PAIRS])


@cache
def central():
    return sum(w.ob.character(p)*np.eye(66, dtype=int)[lift(p)]
               for p in w.ob.marker.geometry()[1][::2])


@cache
def modes(pole, k):
    """One vector on each price, with value multiplied by root k on turning the word."""
    h, odd, _ = w.chamber()
    j = lift(turn(pole))
    proj = sum(np.linalg.matrix_power(np.eye(66, dtype=int)[j], t)
               * ROOTS[-k*t % 5] for t in range(5))/5
    even = 2*central()-odd
    cols = []
    for level, sector in zip(ENERGIES, (odd, even, even, odd), strict=True):
        rank_one = proj@(sector+(h@sector-10*sector)/(2*level-10))/60
        col = rank_one[:, np.argmax(rank_one.diagonal().real)]
        cols.append(col/np.linalg.norm(col))
    return np.column_stack(cols)


def exchange_means():
    """Energy-matched derivatives from the ordinary contact at zero bridge gain."""
    a, b = POLES
    u, l, r = np.array(w.WORDS).T
    signal = 2*(u == a)+(l == a)+(r == a)
    pad = (np.array(w.PAIRS) == b).any(axis=1)
    x = w.chamber()[2]@np.column_stack([modes(a, k) for k in range(1, 5)])/sqrt(66)
    y = np.column_stack([modes(b, k) for k in range(1, 5)])
    charged = x.conj().T@(signal[:, None]*x)
    neutral = y.conj().T@(pad[:, None]*y)
    out = {}
    for i, j, m in matched():
        first = np.linalg.svd(charged[j::4, i::4], compute_uv=False)
        second = np.linalg.svd(neutral[m::4, 0::4], compute_uv=False)
        strengths = np.outer(first, second)/2
        out[f"{i}{j}{m}"] = [float(strengths.min()), float(strengths.max())]
    return out


def matched():
    return [(1, 0, 1), (2, 0, 2), (3, 0, 3), (3, 1, 2), (3, 2, 1)]


def words():
    """Two L followed by three U, each group unordered."""
    pairs = np.array(list(combinations(range(24), 2)), dtype=np.int16)
    triples = np.array(list(combinations(range(24), 3)), dtype=np.int16)
    i, j = np.nonzero(~(pairs[:, None, :, None] == triples[None, :, None, :]).any(axis=(2, 3)))
    x = np.column_stack([pairs[i], triples[j]])
    index = np.empty((24,)*5, np.int32)
    index[tuple(x.T)] = np.arange(len(x))
    return x, index


def permute(x, index, p):
    a = p[x]
    a[:, :2].sort(axis=1)
    a[:, 2:].sort(axis=1)
    return index[tuple(a.T)]


def reduce_words(x, index):
    """Independent fivefold orbits. A fixed side misses every selected bin."""
    rep = np.arange(len(x))
    shifts = []
    active = np.ones(len(x), bool)
    for offset, pole in zip((0, 12), POLES, strict=True):
        p = np.arange(24, dtype=np.int16)
        p[offset:offset+12] = turn(pole)+offset
        step = permute(x, index, p)
        active &= step != np.arange(len(x))
        current = rep
        shift = np.zeros(len(x), int)
        for t in range(1, 5):
            current = step[current]
            shift[current < rep] = -t
            rep = np.minimum(rep, current)
        shifts.append(shift)
    reps = np.flatnonzero(active & (rep == np.arange(len(x))))
    ids = np.full(len(x), -1, np.int32)
    ids[reps] = np.arange(len(reps))
    return reps, ids[rep], shifts


def model():
    x, index = words()
    reps, ids, shifts = reduce_words(x, index)
    a = x[reps]
    groups = []
    for edges in (EDGES, tuple((i+12, j+12) for i, j in EDGES), [(8, 22)]):
        rows, targets = [], []
        for i, j in edges:
            p = np.arange(24, dtype=np.int16)
            p[i], p[j] = j, i
            dest = permute(a, index, p)
            moved = dest != reps
            rows.append(np.flatnonzero(moved))
            targets.append(dest[moved])
        groups.append((np.concatenate(rows), np.concatenate(targets)))
    return a, ids, shifts, groups


def generator(book, k, l, speed, gain=GAIN):
    a, ids, (s, t), groups = book
    phases = ROOTS[(k*s+l*t) % 5]
    # The A-to-B write is three thirds per L at B.
    potential = (a[:, :2] >= 12).sum(axis=1)**2/4
    h = 0
    for (row, dst), rate in zip(groups, (1., speed, gain), strict=True):
        keep = ids[dst] >= 0
        potential += rate/2*np.bincount(row, minlength=len(a))
        h += coo_matrix((-rate/2*phases[dst[keep]], (row[keep], ids[dst[keep]])),
                        shape=(len(a), len(a))).tocsr()
    h.setdiag(h.diagonal()+potential)
    return h


def endpoints(a, k, l):
    """All four by four endpoint prices in the same angular bins."""
    i, j, u, v, t = a.T
    valid = (j < 12) & (u < 12) & (v >= 12)
    ix = np.full((12,)*3, -1, int)
    ix[tuple(np.array(w.WORDS).T)] = np.arange(len(w.WORDS))
    iy = np.full((12,)*2, -1, int)
    iy[tuple(np.array(w.PAIRS).T)] = np.arange(66)
    x = w.chamber()[2]@modes(8, k)/sqrt(66)
    y = modes(10, l)
    left = x[ix[u[valid], i[valid], j[valid]]]
    right = y[iy[v[valid]-12, t[valid]-12]]
    return valid, (5*left[:, :, None]*right[:, None, :]).reshape(-1, 16)


def transfer(book, k, l, speed, time=TIME, gain=GAIN):
    """Project the exact open evolution after a finite wait, up to a common phase."""
    h = generator(book, k, l, speed, gain)/13.5
    h.setdiag(h.diagonal()-1)
    valid, end = endpoints(book[0], k, l)
    prev = np.zeros((h.shape[0], 4), complex)
    prev[valid] = end[:, ::4]
    curr = h@prev
    weights = (-1j)**np.arange(201)*jv(np.arange(201), 13.5*time)
    total = weights[0]*prev+2*weights[1]*curr
    for weight in weights[2:]:
        prev, curr = curr, 2*(h@curr)-prev
        total += 2*weight*curr
    if np.linalg.norm(total.conj().T@total-np.eye(4)) > 1e-11:
        raise ArithmeticError("Check evolution")
    return (end.conj().T@total[valid]).reshape(4, 4, 4)


def rates(book, speed):
    """Keep A's angular bin between releases. B is prepared independently."""
    data = np.array([[abs(transfer(book, k, l, speed))**2 for l in (1, 2)] for k in (1, 2)])
    return data.mean(axis=1)


def read(rng, n, prob):
    """A by B price counts and one refusal for all other outcomes."""
    if prob.min() < 0 or prob.sum() > 1+1e-12:
        raise ArithmeticError("Invalid exit table")
    bank = rng.multinomial(n, [*prob.ravel(), max(0., 1-prob.sum())])
    return dict(trials=n, prices=bank[:-1].reshape(4, 4).tolist(), other=int(bank[-1]))


def interval(k, n):
    """Invert the binomial Bernstein bound for the mean."""
    if not 0 <= k <= n or n == 0:
        raise ValueError("Check counts")
    t = log(1024/.01)
    lower = k+2*t/3-sqrt(2*t*k+4*t*t/9)
    upper = k+4*t/3+sqrt(2*t*k+16*t*t/9)
    return [max(0., lower/n), min(1., upper/n)]


def sample(rng, prob):
    # Uniform ULL and UU words. One rank-four window at B, four at A.
    accepted = rng.multinomial(TRIALS, [16/(660*66)]*4+[1-64/(660*66)])
    first = [read(rng, int(n), p) for n, p in
             zip(accepted[:4], prob.mean(axis=0).transpose(2, 0, 1), strict=True)]
    second, joint = [], []
    for j in (1, 2):
        reached = first[3]["prices"][j][3-j]
        # Erase only B's preparation by a sharp pair reading and uniform rerouting.
        n = int(rng.binomial(reached, 4/66))
        post = prob[:, j, 3-j, 3]
        next_table = np.average(prob[:, :, :, j], axis=0, weights=post)
        bank = read(rng, n, next_table)
        bank["reset_misses"] = reached-n
        second.append(bank)
        joint.append(interval(bank["prices"][0][j], first[3]["trials"]))
    signal = [interval(first[i]["prices"][j][m], first[i]["trials"]) for i, j, m in matched()]
    # Independent angular preparation predicts a product of the two single-leg frequencies.
    fresh = [[a*b*4/66 for a, b in zip(up, down, strict=True)]
             for up, down in zip(signal[3:], signal[:2], strict=True)]
    return dict(misses=int(accepted[-1]), first=first, second=second, signal=signal,
                joint=joint, fresh=fresh)


def run():
    book = model()
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=TRIALS, derivatives=exchange_means(),
                common=sample(rng, rates(book, 1.)), detuned=sample(rng, rates(book, .5)))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
