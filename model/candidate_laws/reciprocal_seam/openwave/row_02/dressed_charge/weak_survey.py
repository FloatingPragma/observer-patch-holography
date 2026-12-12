"""Identify the angular line in a survey of all final energies without an energy cut."""

from functools import cache
import json
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import eigh

from . import weak_zero as z

w = z.w
N = 2**18
STEP = 1/8
TRIALS = 2**42
SEED = 79044661258016
WINDOW = 6
BUFFER = 14
TAIL = (2*WINDOW+1)*(2/BUFFER)**8


@cache
def chamber():
    """Thirty actual exchanges and the simultaneous angular and weak readouts."""
    indices = dict(zip(w.WORDS, range(660), strict=True))
    words = np.array(w.WORDS)
    eye = np.eye(660)

    def move(p):
        return [indices[i, *sorted((j, k))] for i, j, k in p[words]]

    h = np.zeros_like(eye)
    for x, y in z.p.gp.CELL_SEAMS:
        p = np.arange(12)
        p[x], p[y] = y, x
        h += (eye-eye[move(p)])/2
    group = w.ob.marker.geometry()[1][::2]
    four = sum(w.ob.character(p)*eye[move(p)] for p in group)/15
    a = w.ob.chamber()[2]
    odd = (four-four[move(a)])/2
    triple = np.sort(words, axis=1)
    quartet = np.all(triple[:, None] == triple, axis=-1)/3
    return h, odd, quartet


@cache
def lines():
    # Compute the detector probabilities on the full word space. No
    # eigenvalue or spectral index is passed to the peak reader.
    energy, states = eigh(chamber()[0])
    # Degenerate contributions have identical Fourier laws. Limit the
    # numerical grouping width to 1e-12 in exchange units.
    start = np.r_[0, np.flatnonzero(np.diff(energy) > 1e-13)+1]
    if np.max(np.maximum.reduceat(energy, start)-energy[start]) > 1e-12:
        raise ArithmeticError("Unresolved numerical degeneracy")
    return energy[start], states, start


def source(prepared):
    if not prepared:
        return 3/176, z.three_sharp()
    r, prob = z.intermediate()
    v = z.p.issued(0, r)
    return 3/11*prob/8*(v@v), v/np.linalg.norm(v)


def measure(v):
    _, odd, quartet = chamber()
    selected = odd@v
    q = quartet@selected
    parts = np.column_stack([selected-q, q, v-selected])
    _, basis, start = lines()
    return np.add.reduceat(abs(basis.T@parts)**2, start, axis=0)


def kernel(centre, n=N):
    """Four convolved uniform amplitude windows on the clock register."""
    bins = np.arange(n)
    d = (bins-centre+n/2) % n-n/2
    weights = (np.sinc(d/4)/np.sinc(d/n))**8
    return weights/weights.sum()


def spectrum(gain):
    values = lines()[0]
    table = np.hstack([measure(source(flag)[1]) for flag in (False, True)])
    out = np.zeros((N, 6))
    for value, row in zip(values, table, strict=True):
        centre = (gain*value+z.field())*STEP*N/(2*pi)
        out += kernel(centre)[:, None]*row
    return out


def draw(rng, probability, table):
    n = int(rng.binomial(TRIALS, probability))
    if abs(table.sum()-1) > 1e-10:
        raise ArithmeticError("Missing sector")
    p = table.ravel()/table.sum()
    return rng.multinomial(n, p).reshape(table.shape)


def peak(counts, n, single=False):
    """First significant local maximum of the angular counts. No target setting."""
    if len(counts) != N or n <= 0:
        raise ValueError("Invalid detector data")
    error = sqrt(log(128*N/.01)/(2*n))+1e-7
    candidates = np.flatnonzero((counts >= np.roll(counts, 1)) &
                                (counts > np.roll(counts, -1)) & (counts > 2*n*error))
    if not candidates.size:
        raise ValueError("No resolved maximum")
    # A standard has a single tone. At high counts even its sidelobes
    # can pass the significance cut that starts a multi-line survey.
    index = int(counts.argmax()) if single else int(candidates[0])
    if single:
        # A known single tone in the first half turn. Beyond two bins
        # even the largest sidelobe is too small to give this frequency.
        if counts[index]/n-error <= (2/3)**8 or index >= N//2:
            raise ValueError("Unresolved standard")
        return index, (index-2, index+2), float(counts[index]/n-error)
    bins = np.arange(index-WINDOW, index+WINDOW+1) % N
    mass = counts[bins].sum()/n
    if mass <= error+TAIL:
        raise ValueError("Window could be spectral leakage")
    spread = WINDOW+BUFFER
    return index, (index-spread, index+spread), float(mass-error-TAIL)


def scan(rng, probability, table, calibration):
    counts = draw(rng, probability, table)
    n = int(counts.sum())
    index, bracket, floor = peak(counts[:, 0], n)
    bins = np.arange(index-WINDOW, index+WINDOW+1) % N
    r = list(map(int, counts[bins].sum(axis=0)))
    delta = z.p.difference(bracket, calibration["field"])
    width = z.p.difference(calibration["one"], calibration["zero"])
    if min(delta) < 0 or min(width) <= 0:
        raise ValueError("Invalid calibration")
    return dict(trials=TRIALS, refused=TRIALS-n, totals=counts.sum(axis=0).tolist(),
                window=r, centre=index, energy=[delta[0]/width[1], delta[1]/width[0]],
                angular_floor=floor)


def run():
    rng = np.random.default_rng(SEED)
    calibration, centres = {}, {}
    for key, energy in (("zero", 0.), ("one", 1.), ("field", z.field())):
        dist = kernel(energy*STEP*N/(2*pi))
        counts = draw(rng, 1., dist)
        i, bounds, _ = peak(counts, TRIALS, single=True)
        calibration[key], centres[key] = bounds, i
    result = {}
    for key, g in (("unit", 1.), ("half", .5)):
        table = spectrum(g)
        result[key] = [scan(rng, source(flag)[0], t, calibration)
                       for flag, t in zip((False, True), np.hsplit(table, 2), strict=True)]
    # A time record removes the cross terms in the exposure register.
    # The marginal angular rate is unchanged.
    marginal = measure(source(False)[1])[:, 0].sum()
    copies = int(rng.binomial(TRIALS, source(False)[0]))
    marked = rng.multinomial(copies, [marginal/N]*N+[1-marginal])[:-1]
    return dict(seed=SEED, bins=N, calibration=centres, scans=result,
                marked=dict(copies=copies, kept=int(marked.sum()), maximum=int(marked.max())))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
