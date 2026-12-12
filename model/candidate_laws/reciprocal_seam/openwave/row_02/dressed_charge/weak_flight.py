"""Release the three singles carrying the calibrated angular line into five contacts."""

from functools import cache
from itertools import combinations
import json
from math import comb, log, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from . import weak_star as star, weak_threshold as threshold

p = threshold.p.passage
w = threshold.w
SEED = 79044661258031
TRIALS = 2**50
TIME = 128
# A and B have twelve positions each. Four leaves have one mouth apiece.
# H and C also expose one neighbour of their respective mouths.
EXTRA = ((24, 28), (25, 29))
CELLS = (tuple(range(12)), tuple(range(12, 24)), (24, 28), (25, 29), (26,), (27,))
SIDE = CELLS[1]+CELLS[3]+CELLS[5]
WORDS = np.array([(i, j, k) for j, k in combinations(range(30), 2)
                  for i in range(30) if i not in (j, k)])
INDEX = np.full((30,)*3, -1, dtype=int)
INDEX[tuple(WORDS.T)] = np.arange(len(WORDS))
INDEX[tuple(WORDS[:, [0, 2, 1]].T)] = np.arange(len(WORDS))
RIGHT = np.isin(WORDS, SIDE)
SINGLES = RIGHT.sum(axis=1)
LOWERS = RIGHT[:, 1:].sum(axis=1)
CENTRE = SINGLES/3
NEGATIVE = LOWERS-CENTRE


def fluxes(negative, prepared):
    """Solve each signed tree cut in central-to-peer order, with the X supply fixed."""
    if len(negative) != 6 or sum(negative) != 10+prepared:
        raise ValueError("Check negative inventory")
    # H holds V,D,D before preparation, then U,L,U. C receives three from X.
    demand = np.array([0, 0, 3*prepared, 12, 9, 9])-3*np.array(negative)
    ab = -(demand[1]+demand[3]+demand[5])
    return np.array([ab, *(-demand[2:])])


def verify_links():
    """Each signed level at each exposed mouth agrees with the cut update."""
    owners = (p.o.A, p.o.B, p.o.H, p.o.C, 1553752996, 1553752666)
    exposure = ((3, 2), (0, 1), (1,), (2,))
    def slot(owner, port):
        return CELLS[owner][port if owner < 2 else exposure[owner-2].index(port)]

    ends = [(owners.index(a), owners.index(b)) for a, _, b, _ in p.GATES]
    for (x, y), (_, i, _, j), bridge in zip(ends, p.GATES, p.BRIDGES, strict=True):
        if (slot(x, i), slot(y, j)) != bridge:
            raise ValueError("Incorrect cut")
    # Check every column of the linear update against an actual charged swap.
    negatives = np.array([4, 3, 1, 1, 1, 1])
    before = fluxes(negatives, 1)
    for index, (x, y) in enumerate(ends):
        term = threshold.meter.swap_term(4, 5, int(before[index]))
        after = negatives.copy()
        after[x] += 1
        after[y] -= 1
        expected = before.copy()
        expected[index] = term.flux
        if not np.array_equal(expected, fluxes(after, 1)):
            raise ValueError("Signed cut mismatch")


def source():
    """Stage complementary V,D,D at H on three extra slots. Count each coin once."""
    threshold.p.check_opening()
    if not {(2, 3), (0, 1)} <= set(p.cur.EDGES):
        raise ValueError("Check exposed leaf edges")
    sites, edges, *_ = p.o.layout()
    if tuple(sorted((sites.index(p.o.X), sites.index(p.o.C)))) not in edges:
        raise ValueError("Missing colour supply")
    verify_links()
    first = comb(28, 9)/comb(30, 10)
    r, keep = threshold.z.intermediate()
    final = threshold.p.issued(0, r)*sqrt(2*comb(27, 9)/comb(28, 9))
    low = w.select(final)[2][0]
    v = w.chamber()[2]@low/sqrt(66)
    probability = first*keep*threshold.services()[0]*(v@v)
    return float(probability), v/np.linalg.norm(v)


def swap(i, j):
    perm = np.arange(30)
    perm[i], perm[j] = j, i
    return INDEX[tuple(perm[WORDS].T)]


@cache
def generator(bridges=5):
    """Simultaneous ordinary exchange with signed writes, electric price parked."""
    if bridges not in (1, 5):
        raise ValueError("Invalid launch")
    rows, cols = [], []
    for edge in p.CENTRE+EXTRA+p.BRIDGES[:bridges]:
        nxt = swap(*edge)
        ids = np.flatnonzero(nxt != np.arange(len(WORDS)))
        rows.extend(ids)
        cols.extend(nxt[ids])
    h = coo_matrix((np.full(len(rows), -.5), (rows, cols)),
                   (len(WORDS), len(WORDS))).tocsr()
    h.setdiag(-h.sum(axis=1).A.ravel())
    return h


def lift(cell, v):
    rows = INDEX[tuple((np.array(w.WORDS)+12*cell).T)]
    cols = np.zeros((len(WORDS), *v.shape[1:]), dtype=v.dtype)
    cols[rows] = v
    return cols


@cache
def flight(bridges=5):
    """Four directions without any intermediate selection."""
    start = lift(0, star.basis())
    return expm_multiply((-1j*TIME)*generator(bridges), start)


def packet():
    _, v = source()
    return flight()@(star.basis().T@v)


def price(v, bridges=5):
    return float(np.vdot(v, generator(bridges)@v).real)


def fillings(m, j):
    """Of 27 spectator positions, m are inside the region, of which j are D."""
    return comb(m, j)*comb(27-m, 9-j)/comb(27, 9)


def terminal(v):
    """All joint readings of right singles, lowers and doubles."""
    rates = np.zeros((4, 3, 10))
    for k in range(4):
        for l in range(3):
            mass = np.sum(abs(v[(SINGLES == k) & (LOWERS == l)])**2)
            rates[k, l] = [mass*fillings(15-k, j) for j in range(10)]
    return rates


def interval(centre, n, span=1.):
    if n <= 0:
        raise ValueError("No retained comparisons")
    e = span*(sqrt(log(8192/.01)/(2*n))+1e-9)
    return [float(centre-e), float(centre+e)]


def read(counts):
    bank = np.asarray(counts)
    n = int(bank.sum())
    if bank.shape != (4, 3, 10) or (bank < 0).any() or n <= 0:
        raise ValueError("Incomplete side records")
    s, l, d = np.indices(bank.shape)
    if bank[((s-l) < 0) | ((s-l) > 1)].any():
        raise ValueError("Wrong single inventory")
    # Subtract the uniform ten-double calibration on these fifteen slots.
    load = ((s+2*d)*bank).sum()/n-10
    charge = ((l+d)*bank).sum()/n-5
    return dict(load=interval(load, n, 21), charge=interval(charge, n, 11),
                centre=interval((s*bank).sum()/(3*n), n),
                all_right=interval(bank[3].sum()/n, n))

def field_price(v):
    """Mean squared price on the five active links, including spectator variance."""
    weights = abs(v)**2
    total = 0.
    for slots, backing in [(SIDE, 21), (CELLS[2], 3), (CELLS[3], 12),
                           (CELLS[4], 9), (CELLS[5], 9)]:
        hit = np.isin(WORDS, slots)
        m = len(slots)-hit.sum(axis=1)
        mean = backing-3*hit[:, 1:].sum(axis=1)-m
        # The number of doubles in m slots is hypergeometric.
        total += float(weights@(mean**2+2*m*(27-m)/26))/36
    return total


def receipt(rng, v):
    n = int(rng.binomial(TRIALS, source()[0]))
    probs = terminal(v)
    counts = rng.multinomial(n, (probs/probs.sum()).ravel()).reshape(probs.shape)
    # Separate bank. Require all three singles in B's twelve slots and the same line.
    b = lift(1, star.basis())
    weight = float(np.linalg.norm(b.T@v)**2)
    accepted = int(rng.binomial(TRIALS, source()[0]))
    k = int(rng.binomial(accepted, weight))
    filling = int(rng.binomial(k, fillings(9, 5)))
    return dict(prepared=n, counts=counts.tolist(), **read(counts),
                angular=[TRIALS-accepted, accepted-k, k-filling, filling],
                recovered=interval(k/accepted, accepted),
                original=interval(filling/accepted, accepted))


def certify(rng, copied):
    """Two mutually unbiased bases at A's reference and at B. All arrivals count."""
    # The analysed transmission matrix comes from the fixed apparatus, before counts.
    transfer = lift(1, star.basis()).T@flight()/2
    left, sigma, right = np.linalg.svd(transfer)
    probability = float(sigma@sigma)
    aligned = left.conj().T@transfer@right.conj().T/sqrt(probability)
    density = np.outer(aligned.ravel(), aligned.ravel().conj())
    if copied:
        marks = np.repeat(np.arange(4), 4)
        density *= marks[:, None] == marks
    lower = -1.
    banks = []
    for mode in (np.eye(4), np.fft.fft(np.eye(4))/2):
        test = np.kron(mode, mode.conj())
        rates = np.diag(test@density@test.conj().T).real
        n = int(rng.binomial(TRIALS, source()[0]))
        ok = int(rng.binomial(n, probability))
        probs = np.clip(rates, 0., 1.)
        counts = rng.multinomial(ok, probs/probs.sum()).reshape(4, 4)
        agreement = interval(np.trace(counts)/ok, ok)
        lower += agreement[0]
        banks.append(dict(prepared=n, arrivals=ok, counts=counts.tolist(),
                          probability=interval(ok/n, n), same=agreement))
    return dict(banks=banks, fidelity_lower=lower)


def run():
    prob, v = source()
    incoming = lift(0, v)
    out = packet()
    rng = np.random.default_rng(SEED)
    evolved = expm_multiply((-1j*TIME)*generator(1), incoming)
    return dict(trials=TRIALS, seed=SEED, rate=prob, time=TIME,
                full=receipt(rng, out), one=receipt(rng, evolved),
                energy=[price(x) for x in (incoming, out)],
                parked_field=[field_price(x) for x in (incoming, out)],
                two_bases=certify(rng, False), copied=certify(rng, True))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
