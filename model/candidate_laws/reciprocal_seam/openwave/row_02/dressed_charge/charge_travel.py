"""Calibrated charge insertion, coherent recovery and current on the terminal arm."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
import heapq
from itertools import combinations
from math import isqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from . import medium_bounds as arm
from . import terminals

EPS = F(1, 10**8)
TICKS = 10**18
DURATION = {8: 2**16, 12: 2**19, 16: 2**23}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def proposal(diag, rate, adjacency):
    """Improve tiny tail amplitudes before the independent integer check."""
    start, shift = arm._trial(diag, rate, adjacency)
    rows = np.cumsum([0]+[len(row) for row in adjacency])
    cols = [j for row in adjacency for j in row]
    moves = sparse.csr_matrix((np.ones(len(cols)), cols, rows), shape=(len(diag),)*2)
    v = np.array(start, dtype=float)*2.**-256
    scale = rate/(np.array(diag) - shift/2**48)
    for _ in range(120):
        v = (v + 7*scale*(moves @ v))/8
    return [max(1, int(a*2.**320)) for a in v]


def certificate(x, diag, rate, adjacency):
    """Width of component ratios and gap of the auxiliary weighted Laplacian."""
    require(len(x) == len(diag) and min(x) > 0, "positive trial required")
    ratios = [((d*a-rate*sum(x[j] for j in row))*TICKS)//(arm.UNIT*a)
              for d, a, row in zip(diag, x, adjacency, strict=True)]
    width = F(max(ratios)-min(ratios)+1, TICKS)

    # Grow a spanning tree from the maximum, visiting heavier words first.
    root = x.index(max(x))
    parent = [-1]*len(x)
    depth = [0]*len(x)
    order = []
    queue = [(-x[root], root)]
    parent[root] = root
    while queue:
        _, i = heapq.heappop(queue)
        order.append(i)
        for j in adjacency[i]:
            if parent[j] < 0:
                parent[j] = i
                depth[j] = depth[i]+1
                heapq.heappush(queue, (-x[j], j))
    require(len(order) == len(x), "disconnected sector")
    mass = [a*a for a in x]
    load = 0
    for i in order[:0:-1]:
        j = parent[i]
        edge = x[i]*x[j]
        load = max(load, (mass[i]+edge-1)//edge)
        mass[j] += mass[i]
    gap = F(rate, arm.UNIT*max(depth)*load)
    require(2*width <= EPS*gap, "insufficient eigenvector resolution")
    return width, gap


def high_tail(diag, rate, adjacency, start):
    """Bound total weight at internal energy >= 18 on this sharp word."""
    if max(d+rate*len(row) for d, row in zip(diag, adjacency, strict=True)) < 18*arm.UNIT:
        return F(0)
    # B^k T_k(H/7-1) has integer entries for B = 7*UNIT.
    b = 7*arm.UNIT
    diag = [d-b for d in diag]
    prev = [int(i == start) for i in range(len(diag))]

    def multiply(x):
        return [d*a - rate*sum(x[j] for j in row)
                for d, a, row in zip(diag, x, adjacency, strict=True)]

    word = multiply(prev)
    lo, hi = 1, 11*arm.UNIT
    for _ in range(2, 31):
        word, prev = [2*a-b*b*c for a, c in zip(multiply(word), prev, strict=True)], word
        hi, lo = 22*arm.UNIT*hi - b*b*lo, hi
    return F(sum(a*a for a in word), hi*hi)


def sector(m, sign, gain, field=True, contrast=False):
    diag, rate, adjacency = arm._matrix(m, sign, gain, 0)
    if not field:
        diag = [rate*len(row) for row in adjacency]
    if contrast:
        diag = [d+8*arm.UNIT*len(row) for d, row in zip(diag, adjacency, strict=True)]
    x = proposal(diag, rate, adjacency) if field else [1]*len(diag)
    width, gap = certificate(x, diag, rate, adjacency)
    words = [sum(1 << i for i in sites) for sites in combinations(range(m), m//2+sign)]
    if field and not contrast:
        # The donor changes only seat 1 for the negative starting word.
        seed = sum(1 << i for i, bit in enumerate(terminals.prepare(m)) if bit)
        require(seed % 2 == 0, "occupied launch site")
        start = words.index(seed + sign)
        require(width < F(1, 10**12) and DURATION[m]*gap >= 100, "unresolved filter")
        require(F(x[start]**2, sum(a*a for a in x))-2*EPS >= F(1, 1000), "small yield")
        require(high_tail(diag, rate, adjacency, start) < F(1, 10**20), "clock alias")
    return dict(zip(words, x, strict=True))


def response(vector, gain, m):
    """Bond current coefficient or half the work of a pi phase step."""
    norm = sum(a*a for a in vector.values())
    result = []
    for j in range(m-1):
        mask = 3 << j
        cross = sum(a*vector[w ^ mask] for w, a in vector.items() if ((w >> j) & 3) == 1)
        result.append(F(gain)*cross/norm)
    return result


def weight(x, y, j):
    """Success p and lowest-line fraction z on inserting at site j (zero based)."""
    mask = 1 << j
    kept = {w | mask: a for w, a in x.items() if not w & mask}
    norm = sum(a*a for a in kept.values())
    p = F(norm, sum(a*a for a in x.values()))
    require(p >= F(1, 4), "small launch probability")
    z = F(sum(a*y[w] for w, a in kept.items())**2, norm*sum(b*b for b in y.values()))
    return p, z


def root_up(x):
    return F(isqrt((x.numerator*TICKS**2)//x.denominator)+1, TICKS)


def detector_bounds(first, last):
    """Lower bound on local recovery, upper bound at the opposite end at any delay."""
    a, b = first[1]-10*EPS, last[1]+10*EPS
    require(1 >= a > b >= 0 and a > F(1, 2), "unresolved endpoint comparison")
    stay = (first[0]-2*EPS)*(2*a-1)**2
    far = (last[0]+2*EPS)*(root_up(a*b)+root_up((1-a)*(1-b)))**2
    require(stay > far, "recovery intervals overlap")
    return stay, far


@lru_cache(maxsize=12)
def comparison(m, gain, field=True):
    x, y = (sector(m, sign, gain, field) for sign in (0, 1))
    weights = tuple(weight(x, y, j) for j in range(m))
    base, charged = response(x, gain, m), response(y, gain, m)
    changes = tuple(b-a for a, b in zip(base, charged, strict=True))
    return weights, changes


def load_control(gain):
    neutral, charged = (sector(8, sign, gain, contrast=True) for sign in (0, 1))
    return sum(response(charged, gain, 8))-sum(response(neutral, gain, 8))


def trial_panel():
    """Eight seats at unit gain. Outcomes are minus, failed return, plus."""
    rng = np.random.default_rng(1083)
    diag, rate, neighbours = arm._matrix(8, 1, 1, 0)
    degree = np.array([len(row) for row in neighbours])
    hop = np.zeros((len(diag), len(diag)))
    for i, row in enumerate(neighbours):
        hop[i, row] = -rate
    for field in (True, False):
        h = (np.diag(diag if field else rate*degree)+hop)/arm.UNIT
        x = sector(8, 0, 1, field)
        codes = np.array([sum(1 << i for i in sites) for sites in combinations(range(8), 5)])
        norm = sum(a*a for a in x.values())**.5

        def inject(j):
            return np.array([x.get(int(code) ^ (1 << j), 0)/norm for code in codes])

        launch = inject(0)
        state = expm_multiply(-18j*h, launch/np.linalg.norm(launch))
        for j in (0, 7):
            returned = np.sum(abs(state[((codes >> j) & 1) == 1])**2)
            score = abs(inject(j) @ state)**2
            probs = [(returned-score)/2, 1-returned, (returned+score)/2]
            counts = rng.multinomial(32768, probs)
            yield field, j+1, float(score), counts.tolist()


def report():
    for gain in (1, .5):
        for m in (8, 12, 16):
            schedule, change = comparison(m, gain)
            local, remote = detector_bounds(schedule[0], schedule[-1])
            require(sum(change) + 2*F(gain)*(m-1)*EPS < 0, "unresolved net response")
            print("Sites", m, "gain", gain, "first and last (p, z)",
                  [tuple(map(float, s)) for s in (schedule[0], schedule[-1])])
            print("Local lower and remote upper", float(local), float(remote))
            print("Excess current, all then individual", float(sum(change)), list(map(float, change)))
            control, off = comparison(m, gain, False)
            require(all(entry == (F(1, 2), F(m//2+1, m)) for entry in control)
                    and sum(off) == -F(gain)/m, "wrong field-off control")
        print("Eight seats with neighbour load cost", float(load_control(gain)))
    print("54-record forecasts and simulated counts", list(trial_panel()))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
