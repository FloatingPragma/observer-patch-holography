"""Date a shared wait from ordinary charge questions and predict a second preparation."""

from functools import lru_cache

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ....base import release
from . import charge as c
from . import replay

WATCH = (1, 2, 5, 1, 3, 5, 2, 3, 5)
HELD = (5, 1, 1, 5, 2, 1, 5, 2, 1)
FIRST = (0, 4, 8)
LAST = (1, 2, 3, 5, 6, 7)
SHIFTS = (0, 1, 7, 23)
LATER = (3, 11)
PERIOD = 4096
DATES = 4
WATCH_N = 2**22
HELD_N = 2**18
UNIT = 10**8
QUESTIONS = 1024
FAIL = .01


def draws():
    rng = np.random.default_rng(381113)
    return [rng.choice(PERIOD, DATES, replace=False).tolist() for _ in range(4)]


def tolerance(n):
    # Simultaneous Hoeffding intervals. Reserve 1e-8 for evaluation and rounding.
    return np.sqrt(np.log(2*QUESTIONS/FAIL)/(2*n)) + 1e-8


def simulate(rng, n, prob):
    """Sample grouped independent yes counts after rounding the event law."""
    p = np.rint(prob*UNIT)/UNIT
    return rng.binomial(n, p).tolist()


@lru_cache(maxsize=2048)
def local(prices, swaps):
    """Independent OPH evaluation of a connected block of one whole matching."""
    h = np.diag(np.array(prices)/release.PHASE_DENOMINATOR)
    for swap in swaps:
        h += release.RATE * (np.eye(len(prices))-np.eye(len(prices))[list(swap)])
    return expm(-1j*h)


def matching(sector, group):
    # At most three disjoint transpositions act. Each orbit has at most eight words.
    size = len(sector.words)
    rows = np.arange(size)
    joins = sum(csr_matrix((np.ones(size), (rows, sector.swaps[k])), shape=(size, size))
                for k in group)
    _, labels = connected_components(joins, directed=False)
    order = np.argsort(labels, kind="stable")
    prices = (np.array(sector.fluxes)**2).sum(axis=1)
    blocks = []
    for ix in np.split(order, np.flatnonzero(np.diff(labels[order]))+1):
        assert len(ix) <= 8
        permutations = tuple(tuple(np.searchsorted(ix, sector.swaps[k, ix])) for k in group)
        block = local(tuple(prices[ix]), permutations)
        blocks.append((np.repeat(ix, len(ix)), np.tile(ix, len(ix)), block.ravel()))
    a, b, values = (np.concatenate(part) for part in zip(*blocks, strict=True))
    return csr_matrix((values, (a, b)), shape=joins.shape)


def native(offset, word):
    priority = c.registration()["priority"]
    order = np.argsort(priority).tolist()
    links = [(k, k+1) for k in order]
    cuts = np.cumsum([-3 if x == 5 else 1 for x in word])+offset
    sector = release.Sector(links, dict(enumerate(word)), cuts[order])
    assert tuple(tuple(order[j] for j in g) for g in sector.layers) == c.LIST
    return np.array(sector.words), [matching(sector, g) for g in sector.layers]


def fresh(offset, word):
    stock = replay.words(tuple(word.count(x) for x in (1, 2, 3)))
    return stock, list(replay.sharp_layers(replay.stored(), offset, stock))


def series(word, apparatus, seats, last):
    stock, gates = apparatus
    v = np.all(stock == word, axis=1).astype(complex)
    assert np.count_nonzero(v) == 1
    # Keep one local lower bit per trial. No intermediate records enter the propagation.
    detect = (stock[:, seats] == 5).astype(float)
    out = np.empty((last+1, len(seats)))
    for n in range(last+1):
        out[n] = (abs(v)**2) @ detect
        if n < last:
            for gate in gates:
                v = gate @ v
    assert abs(np.linalg.norm(v)-1) < 1e-9
    return out


def questions(offset, word, apparatus):
    seats, times = (FIRST, SHIFTS) if word == WATCH else (LAST, LATER)
    p = series(word, apparatus(offset, word), seats, PERIOD-1+max(times))
    return np.column_stack([p[t:t+PERIOD] for t in times])


def dates(totals, reference):
    """Only these twelve counts and a calibration table enter the inverse."""
    errors = abs(reference - np.array(totals)/WATCH_N).max(axis=-1)
    return np.argwhere(errors <= tolerance(WATCH_N)).tolist()
