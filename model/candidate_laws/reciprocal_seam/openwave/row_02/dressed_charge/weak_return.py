"""A returns to B's original double blank when B takes the charged weak excitation."""

from fractions import Fraction
from functools import cache
import json
from math import pi, sqrt

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.special import jv

from . import weak_electric as electric, weak_live as live, weak_moment as moment, weak_survey as survey

f = live.f
SEED = 79044661258056
TIME = 64
TRIALS = 2**52
# One U, an unordered pair of L and one D. All other moving stocks are V.
def moving_words():
    available = np.ones((len(f.WORDS), 30), dtype=bool)
    for site in f.WORDS.T:
        available[np.arange(len(site)), site] = False
    triple, double = np.nonzero(available)
    return np.column_stack((f.WORDS[triple], double)).astype(np.int32)


WORDS = moving_words()
INDEX = np.full((30,)*4, -1, dtype=np.int32)
INDEX[tuple(WORDS.T)] = INDEX[tuple(WORDS[:, [0, 2, 1, 3]].T)] = np.arange(len(WORDS))
SRC = INDEX[tuple(np.array(f.w.WORDS).T[:, :, None])+(np.arange(12, 24),)]
DST = INDEX[tuple(live.ROTATION[np.array(f.w.WORDS)].T[:, :, None]+12)+(np.arange(12),)]
CUTS = np.column_stack([np.isin(WORDS[:, 1:], region).sum(axis=1)
                        for region in (f.SIDE, *f.CELLS[2:])])
FIELDS = 3*CUTS-[4.5, 0, 0, 4.5, 4.5]
PRICE = (FIELDS**2).sum(axis=1)/36+7/16


def swap(i, j):
    """List only pairs changed by the contact. Its signed write is fixed by the cuts."""
    a = np.flatnonzero(np.any((WORDS == i) | (WORDS == j), axis=1))
    perm = np.arange(30)
    perm[[i, j]] = [j, i]
    b = INDEX[tuple(perm[WORDS[a]].T)]
    return a[a != b].astype(np.int32), b[a != b]


@cache
def generator():
    edges = f.p.CENTRE+f.EXTRA+f.p.BRIDGES
    rows, cols = map(np.concatenate, zip(*(swap(*edge) for edge in edges), strict=True))
    h = coo_matrix((np.full(len(rows), -.5), (rows, cols)),
                   (len(WORDS), len(WORDS))).tocsr()
    h.setdiag(PRICE-h.sum(axis=1).A.ravel())
    return h


def launch(initial_flux=3):
    """Three sharp services on A with the B blank undisturbed."""
    live.launch(2)  # Check the contacts, return path and signs.
    prob = 1/12
    e = initial_flux
    for a, b, x in [(6, 0, 5), (0, 6, 4), (0, 6, 5)]:
        terms = [t for t in live.repair_terms(a, b, e) if t.left == x]
        if len(terms) != 2 or terms[0].flux != terms[1].flux:
            raise ValueError("Check sharp service")
        e = terms[0].flux
        prob *= sum(float(t.amplitude)**2 for t in terms)
    if e != initial_flux-3:
        raise ValueError("Unbalanced donor")
    v = np.zeros(len(WORDS))
    v[SRC] = f.threshold.z.three_sharp()[:, None]/sqrt(12)
    return prob, v


def witness():
    """A low doublet amplitude after the double returns. No time evolution cutoff."""
    p = 1009
    h, c, z = (x.astype(np.int64) for x in f.w.chamber())
    lower = z@(10*c+162*(10*c-h@c)) % p
    v = np.zeros(len(WORDS), dtype=np.int64)
    v[SRC] = f.threshold.z.three_sharp().astype(np.int64)[:, None]
    h16 = (16*generator()).astype(np.int64)
    if (h16 != 16*generator()).nnz:
        raise ArithmeticError("Nonintegral field")
    for _ in range(11):
        v = (h16@v) % p
    return int(lower[:, 1]@v[DST].sum(axis=1) % p)


def evolve(h, v, duration):
    """Chebyshev propagation of the real input, with no intermediate registration."""
    if not 0 <= duration <= TIME or abs(h).sum(axis=1).max() > 28:
        raise ArithmeticError("Recheck spectral interval")
    scaled = h/14-eye(len(v))
    x = 14*duration
    orders = np.arange(1601)
    weights = 2*(-1j)**(orders % 4)*jv(orders, x)
    a, b = v, scaled@v
    out = a*weights[0]/2+b*weights[1]
    for j in orders[2:]:
        a, b = b, 2*(scaled@b)-a
        if j % 2:
            out.imag[:] += weights[j].imag*b
        else:
            out.real[:] += weights[j].real*b
    return np.exp(-1j*x)*out


@cache
def flight():
    return evolve(generator(), launch()[1], TIME)


@cache
def reception():
    """A's coherent double return, leaving all 660 U,L,L words at B."""
    q = flight()[DST].sum(axis=1)/sqrt(12)
    return float(np.linalg.norm(q)**2), q/np.linalg.norm(q)


def spectrum(column, gain):
    """The relative field phase is zero on this endpoint pair."""
    weights = survey.measure(column)
    table = np.zeros((survey.N, 3))
    for value, row in zip(survey.lines()[0], weights, strict=True):
        centre = gain*value*survey.STEP*survey.N/(2*pi)
        table += survey.kernel(centre)[:, None]*row
    return table

def acquire(rng):
    rate = launch()[0]
    prepared = int(rng.binomial(TRIALS, rate))
    same = float(np.linalg.norm(flight()[DST])**2)
    arrived = int(rng.binomial(prepared, same))
    ground = int(rng.binomial(arrived, reception()[0]/same))
    return [TRIALS-prepared, prepared-arrived, arrived-ground, ground]


def pointer(rng, gain, calibration):
    counts = acquire(rng)
    column = reception()[1]
    bank = spectrum(column, gain)
    n = counts[-1]
    if abs(bank.sum()-1) > 1e-10:
        raise ArithmeticError("Incomplete spectrum")
    hist = rng.multinomial(n, bank.ravel()/bank.sum()).reshape(bank.shape)
    i, band, floor = survey.peak(hist[:, 0], n)
    bins = np.arange(i-survey.WINDOW, i+survey.WINDOW+1) % survey.N
    delta = survey.z.p.difference(band, calibration["zero"])
    width = survey.z.p.difference(calibration["one"], calibration["zero"])
    if min(delta) < 0 or min(width) <= 0:
        raise ValueError("Check frequency branch")
    return dict(stages=counts, centre=i, totals=hist.sum(axis=0).tolist(),
                window=hist[bins].sum(axis=0).tolist(), weight_floor=floor,
                price=[delta[0]/width[1], delta[1]/width[0]])


def currents(*, minority=False):
    """Charge probes for U,L,L or its L,U,U partner. Neither word contains D."""
    words = np.array(f.w.WORDS)
    lower = words[:, :1] if minority else words[:, 1:]
    neg = (lower[:, :, None] == np.arange(12)).any(axis=1).astype(int)
    index = {x: j for j, x in enumerate(f.w.WORDS)}
    line = f.star.basis()
    output = np.zeros((4, len(words), 4))
    weights = moment.rows()/sqrt(30)
    for (i, j), row in zip(moment.cur.EDGES, weights.T, strict=True):
        perm = np.arange(12)
        perm[i], perm[j] = j, i
        dest = [index[a, *sorted((b, c))] for a, b, c in perm[words]]
        dark = (neg[:, i]-neg[:, j])[:, None]*line[dest]
        output += row[:, None, None]*dark
    return line.T@output


def spin(rng):
    """Separate bank after resolving the low line. Reject the other weak outcome."""
    incoming = f.star.basis().T@reception()[1]
    x, y, oblique, fast = currents()
    rows = {}
    for label, probe in (("parallel", x), ("orthogonal", y), ("oblique", oblique),
                         ("fast", fast), ("marked", y)):
        starts = acquire(rng)
        n = starts[-1]
        a, b = probe@x@incoming, x@probe@incoming
        p = np.array([np.linalg.norm(a+b)**2, np.linalg.norm(a-b)**2])/4
        if label == "marked":
            p[:] = p.mean()
        bright, dark, other = map(int, rng.multinomial(n, [*p, 1-p.sum()]))
        total = bright+dark
        if not total:
            raise ValueError("Unresolved order comparison")
        band = f.interval(bright/total, total)
        rows[label] = dict(stages=starts, outputs=[bright, dark, other],
                           bright=[max(0., band[0]), min(1., band[1])])
    return rows


def work(rng, state):
    """Record the seven switchable edges and all electric costs before selecting."""
    rate = launch()[0]
    n = int(rng.binomial(TRIALS, rate))
    opening = 0.
    for edge in f.EXTRA+f.p.BRIDGES:
        a, b = swap(*edge)
        opening += np.linalg.norm(state[a]-state[b])**2/4
    k = int(rng.binomial(n, opening/7))
    prices, idx = np.unique(PRICE, return_inverse=True)
    probability = np.bincount(idx, weights=abs(state)**2)
    shots = int(rng.binomial(TRIALS, rate))
    hist = rng.multinomial(shots, probability/probability.sum())
    return dict(odd=[n-k, k], edges=f.interval(7*k/n, n, 7), field_values=prices.tolist(),
                field_counts=hist.tolist(),
                field=f.interval(float(prices@hist/shots), shots, float(np.ptp(prices))))


def deposits(rng):
    """Unselected right load and flux records before either local projection."""
    n = int(rng.binomial(TRIALS, launch()[0]))
    right = np.isin(WORDS, f.SIDE)
    load = right.sum(axis=1)+right[:, 3]
    mass = np.bincount(4*load+CUTS[:, 0], weights=abs(flight())**2, minlength=24)
    bank = rng.multinomial(n, mass/mass.sum()).reshape(6, 4)
    return dict(load_negative=bank.tolist(), signed_change=f.interval(bank[:, 2].sum()/n, n),
                both=f.interval(bank[3, 2]/n, n))


def resolved(column, centre):
    """The actual 13-bin output of the search. No eigenvalue cut."""
    _, four, quartet = survey.chamber()
    selected = four@column
    selected -= quartet@selected
    values, vectors, starts = survey.lines()
    # The normalized transform of four m-point uniform boxes, m=N/4.
    n = survey.N
    bins = np.arange(centre-survey.WINDOW, centre+survey.WINDOW+1)[:, None]
    d = bins-values*survey.STEP*n/(2*pi)
    phase = np.exp(2j*pi*(n/2-2)*d/n)
    amp = phase*(np.sinc(d/4)/np.sinc(d/n))**4*sqrt(survey.kernel(0)[0])
    index = np.repeat(np.arange(len(values)), np.diff(np.r_[starts, len(vectors)]))
    return vectors@((vectors.T@selected)[:, None]*amp.T[index])


def electrical(rng, centre):
    """Count flux changes at Y' and C on separate copies within the blind window."""
    # A negative label makes the field at B's port 1 change from -9/2 to -3/2.
    for i, label in enumerate(electric.LABELS):
        step = electric.swap_term(label, electric.V, Fraction(-9, 2))
        back = electric.swap_term(step.left, step.right, step.flux)
        change = (step.flux**2-Fraction(81, 4))/36
        if back.flux != Fraction(-9, 2) or abs(np.exp(-1j*pi*float(change))
                                               -electric.pulse("charge")[i]) > 1e-12:
            raise ValueError("Check probe at the receiving port")
    rate, column = reception()
    window = resolved(column, centre)
    words = np.zeros((660, 12), dtype=int)
    for k, (i, j, l) in enumerate(f.w.WORDS):
        words[k, [i, j, l]] = [1, 2, 2]
    rho = sum(electric.marginal(words, v) for v in window.T)
    kept = float(np.trace(rho).real)
    signal = electric.sample(rng, rho/kept, launch()[0]*rate*kept)
    # A uniform double gives the receiver its local zero.
    blank = electric.marginal(3*np.eye(12, dtype=int), np.ones(12)/sqrt(12))
    background = electric.sample(rng, blank, 1.)
    excess = survey.z.p.difference(signal["price"], background["price"])
    return dict(signal=signal, background=background, price=excess, trials=electric.q.TRIALS)


@cache
def run():
    rng = np.random.default_rng(SEED)
    calibration = {}
    for label, value in (("zero", 0), ("one", 1)):
        p = survey.kernel(value*survey.STEP*survey.N/(2*pi))
        hist = rng.multinomial(TRIALS, p)
        calibration[label] = survey.peak(hist, TRIALS, single=True)[1]
    unit = pointer(rng, 1, calibration)
    return dict(seed=SEED, trials=TRIALS, clock=calibration, exposure=TIME,
                unit=unit, half=pointer(rng, .5, calibration),
                spin=spin(rng), opening=work(rng, launch()[1]), closure=work(rng, flight()),
                residue=witness(), right=deposits(rng),
                electric=electrical(rng, unit["centre"]))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
