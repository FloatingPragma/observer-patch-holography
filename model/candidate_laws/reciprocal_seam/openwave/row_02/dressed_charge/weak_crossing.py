"""Cross the calibrated contact with the same excitation used in the pair balance."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from . import weak_angular as angular, weak_pair as pair

w = pair.w
o = pair.passage.o
SEED = 79044661258014
N = 2**42
RADIUS = sqrt(log(8192/.01)/(2*N))+1e-9
LABELS = (0, 4, 5, 6)
TAG = ("vector", "lower", "upper", "orthogonal")


def opening():
    pair.check_opening()
    sites, edges, *_ = o.layout()
    support = ((1553752996, o.A, 12), (1553752665, o.B, 12), (1553752666, o.B, 12),
               (1553752691, o.H, 9), (1553752644, o.H, 9))
    field = Counter({(i, j): q for i, j, q in support})
    field[o.A, o.B] = -6
    face = (o.A, o.B, o.C, o.X, o.Y, 1553752996, o.A)
    for x, y in zip(face, face[1:]):
        if tuple(sorted((sites.index(x), sites.index(y)))) not in edges:
            raise ValueError("Missing circulation link")
        field[x, y] += F(9, 2)
    charge = Counter()
    for (x, y), v in field.items():
        charge[x] += v
        charge[y] -= v
    expected = Counter({i: q for i, _, q in support})
    expected.update({o.A: -18, o.B: -18, o.H: -18})
    if charge != expected or field[o.A, o.B] != -F(3, 2):
        raise ValueError("Unbalanced backing")
    return field[o.A, o.B]


@cache
def columns():
    """Work in the common chart with position zero presented to the two mouths."""
    u = pair.reference(0)
    v = np.array([2*u[i]-u[j]-u[k] for i, j, k in w.WORDS])/sqrt(360)
    a, b = [m/np.linalg.norm(m) for m in pair.lines(0)[1]]
    z = w.chamber()[2]/sqrt(66)
    bright = np.column_stack((v, z@a, z@b))
    words = angular.inventory()
    amplitudes = np.repeat(bright, 126, axis=0)/sqrt(126)
    # The second copy at exactly the lower price. Its spectator sum vanishes.
    matrix = np.zeros((12, 12))
    for (i, j), val in zip(w.PAIRS, a, strict=True):
        matrix[i, j] = matrix[j, i] = val
    i = np.nonzero(words == 1)[1]
    j, k = np.nonzero(words == 2)[1].reshape(-1, 2).T
    mixed = sum(2*matrix[i, d]-matrix[j, d]-matrix[k, d]
                for d in np.nonzero(words == 3)[1].reshape(-1, 5).T)
    hidden = 9*mixed-5*amplitudes[:, 1]*sqrt(66*126)
    return words, np.column_stack((amplitudes, hidden/np.linalg.norm(hidden)))


def contact():
    """Read the mouth contents and contract only the permitted V to L transition."""
    words, states = columns()
    r = pair.lines(0)[0]
    incoming = np.repeat(pair.issued(0, r), 126)/sqrt(126)
    weights = np.array([np.sum(states[words[:, 0] == k]**2, axis=0) for k in range(4)])
    held = np.array([11, 1, 1, 11])/24
    crosses = incoming@states
    if np.max(abs(states[:, 3].reshape(660, 126).sum(axis=1))) > 1e-13:
        raise ArithmeticError("Lost spectator orthogonality")
    crosses[3] = 0.  # The incoming column is constant within each such block.
    return weights, held, abs(crosses)**2


def shifts(v, r, initial):
    """Distribution of B's signed gain in one full swap from the A launch."""
    rates = np.zeros(3)
    for i, left in enumerate(LABELS):
        for j, right in enumerate(LABELS):
            term = swap_term(left, right, initial)
            q = (term.flux-initial)/3
            if q not in (-1, 0, 1):
                raise ValueError("Invalid kick")
            rates[int(q)+1] += v[i]*r[j]
    return rates


def charge(rates, crossing, sign):
    """At a quarter turn, read all B charges, including outside both launch sectors."""
    out = np.zeros(4)
    out[1:3] = .25
    out[:3] += rates/4
    out[1:] += rates[::-1]/4
    out[1:3] += sign*crossing*np.array([-1., 1.])/2
    return out


def signed(rng, rates, transfer, sine=1.):
    banks = [rng.multinomial(N, charge(rates, transfer, s*sine)).tolist() for s in (1, -1)]
    # Antisymmetrize against the other phase.
    slope = np.array([-1, 0, 1, 2])@(np.subtract(*banks))/(2*N)
    return banks, (slope-3*RADIUS, slope+3*RADIUS)


def odd(rng, diagonal, transfer):
    counts = [int(rng.binomial(N, (1-diagonal-s*transfer)/2)) for s in (1, -1)]
    slope = (counts[1]-counts[0])/(2*N)
    return counts, (slope-RADIUS, slope+RADIUS)


def inverse(bounds):
    lo, hi = bounds
    return (1/hi, 1/lo) if lo > 0 else None


def interval_ratio(gap, fast, slow):
    lo, hi = gap
    small = slow[0]-fast[1]
    large = slow[1]-fast[0]
    if min(lo, small) <= 0:
        raise ValueError("Unresolved ordering")
    return lo/large, hi/small


def single_test(rng, rates, transfer, diagonal, curvature, cosine):
    """Test one line without assuming any agreement with the other lines."""
    counts = [int(rng.binomial(N, (1-diagonal-c*transfer)/2)) for c in (1, cosine)]
    measured = (counts[1]-counts[0])/N
    work = (measured-2*RADIUS, measured+2*RADIUS)
    banks, current = signed(rng, rates, transfer, sqrt(1-cosine**2))
    if min(work[0], current[0], curvature[0]) <= 0:
        raise ValueError("Unresolved finite push")
    lo = current[0]**2/(curvature[1]*work[1])
    hi = current[1]**2/(curvature[0]*work[0])

    def scale(y):
        if not 0 < y < 2:
            raise ValueError("No bounded positive inverse")
        return (2*y-1+sqrt(1+4*y))/(4-2*y)

    return dict(counts=counts, banks=banks, work=work, current=current,
                rest=(work[0]*scale(lo), work[1]*scale(hi)))


def run():
    initial = opening()
    occ, held, overlaps = contact()
    rng = np.random.default_rng(SEED)
    # H retains the selected low partner for every setting.
    p_h = pair.lines(3)[1][0]
    herald = pair.branch(-2, -3)*float(p_h@p_h)
    data = {}
    for key, v, p in zip(TAG, occ.T, overlaps, strict=True):
        rates = shifts(v, held, initial)
        diag = v@held
        banks, velocity = signed(rng, rates, p)
        signs, work = odd(rng, diag, p)
        # X alone. The transfer flag is nested inside a positive charge change.
        full = rng.multinomial(N, [rates[0], rates[1], rates[2]-p*p, p*p]).tolist()
        data[key] = dict(source=float(herald*p) if key != "orthogonal" else 0.,
                         probabilities=rates.tolist(), matched=float(p*p), full=full,
                         pointer=banks, current=velocity, parity=signs, curvature=work,
                         inverse=inverse(velocity), control=signed(rng, rates, 0.))
    # The independent chamber readings are made with the contact parked.
    lo, hi, _ = pair.run()["edges"][0]
    # The vector and reference have the same eigenvalue. Check with fresh counts.
    r = pair.blank(pair.reference(0))
    k = r@w.ob.chamber()[0]@r/60
    v = columns()[1][:, 0].reshape(660, 126).sum(axis=1)/sqrt(126)
    index = {word: i for i, word in enumerate(w.WORDS)}
    before = np.array(w.WORDS)
    total = 0.
    for i, j in angular.CELL_SEAMS:
        g = np.arange(12)
        g[i], g[j] = j, i
        swap = [index[a, *sorted((b, c))] for a, b, c in g[before]]
        total += np.linalg.norm(v-v[swap])**2/4
    left, right = map(int, rng.binomial(N, [total/30, k]))
    z = (left-right)*30/N
    costs = [(z-60*RADIUS, z+60*RADIUS), lo["excess"], hi["excess"]]
    result = {}
    for active in (False, True):
        # The measurement at zero imposed phase includes the exchange contact
        # only when active. All common prices drop out of pairwise differences.
        prices = []
        for key, (a, b) in zip(TAG[:3], costs, strict=True):
            term = data[key]["parity"][0]/N
            prices.append((a+term-RADIUS, b+term+RADIUS) if active else (a, b))
        limits = []
        for i in (0, 1):
            gap = pair.difference(prices[i+1], prices[i])
            limits.append(interval_ratio(gap, data[TAG[i]]["inverse"],
                                         data[TAG[i+1]]["inverse"]))
        result["open" if active else "parked"] = limits
    low = data["lower"]
    finite = [single_test(rng, np.array(low["probabilities"]), overlaps[1], occ[:, 1]@held,
                          low["curvature"], cosine) for cosine in (.5, 0.)]
    return dict(seed=SEED, trials=N, radius=RADIUS, banks=data, vector_edges=[left, right],
                costs=costs, squared_speed=result, lower_pushes=finite)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
