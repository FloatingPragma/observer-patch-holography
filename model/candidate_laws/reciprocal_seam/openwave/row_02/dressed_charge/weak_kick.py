"""Count exchange work on the same negative charge labels from two reference stops."""

from itertools import combinations
import json
from math import cos, log, sqrt

import numpy as np

from . import weak_angular as angular, weak_zero as source


SEED = 79044661258022
TRIALS = 2**48
SETTINGS = (0, 1, -1, 3, -3)
w = source.w


def uniform_fill(singles, doubles):
    """The first sites in each tuple are singles. Leave every other site V or D."""
    count = len(singles[0])
    fills = np.array(list(combinations(range(12-count), doubles)), dtype=int)
    words = np.zeros((len(singles), len(fills), 12), dtype=np.int8)
    for sites, block in zip(singles, words, strict=True):
        if count:
            block[:, sites] = (1, 2) if count == 2 else (2,)
        free = np.setdiff1d(np.arange(12), np.array(sites, dtype=int))
        block[np.arange(len(fills))[:, None], free[fills]] = 3
    return words.reshape(-1, 12)


def uniform(words):
    return np.full(len(words), 1/sqrt(len(words)))


def preparations():
    """Acceptance from the prepared zero origin. Codes 0,1,2,3 stand for V,U,L,D."""
    if source.field() != 1.25:
        raise ValueError("Check the booked field change")
    zero = uniform_fill([()], 6)
    yield "zero", zero, uniform(zero), 1., False

    before = sum(q for row, _, q in source.services(2) if row == source.KEPT[:2])
    r, accepted = source.intermediate()
    yield "last", uniform_fill(w.ob.WORDS, 5), np.repeat(r, 252)/sqrt(252), before*accepted, False

    words = angular.inventory()
    for name in ("prepared", "direct"):
        rate, low, _ = source.launch(name)
        prob = float(np.vdot(low, low).real)
        v = np.repeat(w.chamber()[2]@low, 126)/sqrt(66*126*prob)
        yield name, words, v, rate*prob, False
        if name == "prepared":
            yield "copied", words, v, rate*prob, True

    singles = [(i,) for i in range(12)]
    one = uniform_fill(singles, 6)
    rate, low, _ = source.launch("one")
    yield "one", one, uniform(one), rate*float(low@low), False
    # Change the backing and start at all vacancies with only H supplying a double.
    bare = uniform_fill(singles, 0)
    yield "bare", bare, uniform(bare), .5/12, False


def rates(words, column, copied=False):
    """A random axis and edge per copy. Sum over all terminal words on that edge."""
    frame = np.array(w.ob.marker.frame_turns.identity.oriented_cell_frames()[0].evalf(), float).T
    frame /= np.linalg.norm(frame, axis=1, keepdims=True)
    table = frame@frame.T
    weights = 4**np.arange(12, dtype=np.int64)
    keys = words@weights
    order = np.argsort(keys)
    sorted_keys = keys[order]
    n = (words >= 2).astype(int)
    out = np.zeros(len(SETTINGS))
    edges = w.ob.marker.frame_turns.CELL_SEAMS
    for i, j in edges:
        target = keys+(words[:, j]-words[:, i])*(weights[i]-weights[j])
        swap = order[np.searchsorted(sorted_keys, target)]
        if not np.array_equal(keys[swap], target):
            raise ValueError("Incomplete word inventory")
        # Group only for computing the sum. No charge mark is read unless copied.
        delta = n[:, i]-n[:, j]
        amp = column.conj()*column[swap]
        coeff = np.array([amp[delta == d].sum() for d in (-1, 0, 1)])
        if copied:
            coeff[[0, 2]] = 0
        phase = np.outer(SETTINGS, table[:, j]-table[:, i])
        wave = np.exp(1j*phase[..., None]*np.arange(-1, 2))
        out += (1-(wave@coeff).real.mean(axis=1))/2
    out /= len(edges)
    if np.min(out) < -1e-12 or np.max(out) > 1+1e-12:
        raise ArithmeticError("Invalid odd probability")
    return np.clip(out, 0, 1)


def shape(q):
    return (2-cos(q*(1-1/sqrt(5)))-cos(q*2/sqrt(5)))/3


def interval(centre, radius):
    return [centre-radius, centre+radius]


def read(counts):
    energies, errors = [], []
    for lost, even, odd in counts:
        n = even+odd
        if n == 0 or n+lost != TRIALS or min(even, odd, lost) < 0:
            raise ValueError("Check the work bank")
        energies.append(30*odd/n)
        errors.append(30*(sqrt(log(8192/.01)/(2*n))+1e-9))
    work = []
    for i in (1, 3):
        work.append(interval((energies[i]+energies[i+1])/2-energies[0],
                             (errors[i]+errors[i+1])/2+errors[0]))
    return dict(counts=counts, origin=interval(energies[0], errors[0]), work=work,
                prediction=[x*shape(3)/shape(1) for x in work[0]])


def run():
    rng = np.random.default_rng(SEED)
    panels = {}
    for name, words, v, prob, copied in preparations():
        counts = []
        for chance in rates(words, v, copied):
            ok = int(rng.binomial(TRIALS, prob))
            hits = int(rng.binomial(ok, chance))
            counts.append([TRIALS-ok, ok-hits, hits])
        panels[name] = read(counts)
    excess = {}
    for label in ("zero", "last"):
        excess[label] = [source.p.difference(a, b) for a, b in
                         zip(panels["prepared"]["work"], panels[label]["work"], strict=True)]
    return dict(seed=SEED, trials=TRIALS, settings=SETTINGS, panels=panels, excess=excess)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
