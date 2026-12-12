"""An electric acceleration comparison on the spin launch across two ordinary links."""

import json
from math import log, sqrt

import numpy as np
from scipy.linalg import eigvalsh

from . import weak_midpoint as m

t, u, c = m.t, m.u, m.u.c
SEED = 79044661258131
KEY = (7, 6, -1, 34)
LINKS = c.LINKS[1:3]
# Start the field circuit with the flagged D. Reverse it for the other setting.
CIRCUIT = (1553752968, 1553752644, 1553752688, 1553752664,
           1553752996, 1553753016, 1553752968)
R_AXES = ((32, 19, -16), (17, 1, 36))
T_AXES = ((-1, -20, 35), (-21, -33, 9))
CURRENT = np.kron(np.eye(2), u.PAULI[1])
PARITY = np.kron(np.eye(2), u.PAULI[0])
TRIALS = 2**62
STEP = .004
ORDER = 13
ETA = .2
FORCE = .5


def face():
    g = c.p.g
    _, pairs, d, cycle, _ = g.graph()
    y = 0*cycle[:, 0]
    for i, j in zip(CIRCUIT, CIRCUIT[1:]):
        y[pairs.index(tuple(sorted((i, j))))] += (1 if i < j else -1)*3
    if y != 3*cycle[:, 0] or any(d*y):
        raise ArithmeticError("Check face orientation")
    return [int((1 if i < j else -1)*y[pairs.index(tuple(sorted((i, j))))])
            for i, j in c.CUTS]+[0, 0]


def selection(b):
    keys, table = t.chart(b.words)
    row, = np.flatnonzero((keys == KEY).all(axis=1))
    return table[row, [2, 3, 5, 6]]


def release(b):
    rows = selection(b)
    basis, spin = u.frame()

    def leg(side, wait):
        matrix, = t.r.propagate(b, basis, rows, True, waits=[wait], side=side)
        return matrix

    return leg(0, 34)@u.launch(spin), leg(1, 28).T, spin


def apparatus(b):
    """Use all words in the delay. Only the two tested links can change their gain."""
    cuts = c.shift(b.words, third=True)//3
    q = cuts[:, 1]+cuts[:, 2]
    shift = (cuts@np.array(face()))/6
    swaps, pairs = [], []
    for left, right in LINKS:
        p = np.arange(37)
        p[left], p[right] = right, left
        j = b.index[tuple(p[b.words].T)]
        i = np.flatnonzero(q[j] > q)
        if not (q[j[i]] == q[i]+1).all():
            raise ArithmeticError("Wrong orientation")
        swaps.append(j)
        pairs.append((i, j[i]))
    return q, shift, swaps, pairs


def delay(b, apparatus, x, gain, direction):
    """Compute five short waits at once by Taylor expansion about a common phase."""
    q, shift, swaps, pairs = apparatus
    rows = selection(b)
    price = (b.energy+direction*shift-12)[:, None]
    a = np.zeros((len(q), 2), complex)
    a[rows] = x
    waits = np.arange(6)/5
    output = np.repeat(a[None, :, :], len(waits), axis=0)
    for k in range(1, ORDER+1):
        h = b.kinetic@a+price*a
        if gain != 1:
            for j in swaps:
                h += (gain-1)/2*(a-a[j])
        a = (-5j*STEP/k)*h
        for state, f in zip(output[1:], waits[1:], strict=True):
            state += f**k*a
    if np.max(abs(np.linalg.norm(output, axis=(1, 2))-1)) > 1e-11:
        raise ArithmeticError("Incomplete delay")
    for state in output:
        current = sum(np.vdot(state[i], state[j]).imag for i, j in pairs)
        yield state[rows], current, q@(abs(state)**2).sum(axis=1)


def meter(sign):
    """On the returning four words, the sum of the signed swaps has square one."""
    pos, neg = sqrt(1+sign*ETA), sqrt(1-sign*ETA)
    return ((pos+neg)*np.eye(4)+(pos-neg)*CURRENT)/sqrt(8)


def error(n):
    return 2*sqrt(log(8192/.01)/(2*n))+1e-10


def tally(rng, probability, expected):
    n = int(rng.binomial(TRIALS, probability))
    y = int(rng.binomial(n, (1+expected)/2))
    return [TRIALS-n, n-y, y]


def decode(row):
    _, neg, pos = row
    return np.array([(pos-neg)/(pos+neg), error(pos+neg)])


def terminal(rng, y, counted, chance, back, spin, copied=False):
    """Retest the four positions as one flag. Undo the field circuit only there."""
    paths = [np.diag(e)@y for e in np.eye(4)] if copied else [y]
    p = sum(np.linalg.norm(z)**2 for z in paths)
    accepted = int(rng.binomial(counted, min(1., p/chance)))
    z = np.stack([(back@x).ravel() for x in paths])
    arrival = np.linalg.norm(z)**2
    hits = int(rng.binomial(accepted, arrival/p))
    rho = z.T@z.conj()/arrival
    prob = m.distribution(rho, spin, R_AXES, T_AXES)
    return dict(rejected=counted-accepted, failed=accepted-hits, **m.bank(rng, hits, prob))


def probe(rng, chance, data, back, spin, copied=False):
    state, current, q = data
    counts = tally(rng, chance, 2*ETA*current)
    signs = []
    for s, n in zip((-1, 1), counts[1:], strict=True):
        signs.append(terminal(rng, meter(s)@state, n, .5+s*ETA*current, back, spin, copied))
    return dict(counts=counts, terminals=signs, position=tally(rng, chance, (q-1)/3))


def interval(value, radius):
    return [float(value-radius), float(value+radius)]


def linear(weights, values):
    a, d = np.array(values).T
    return np.array([weights@a, abs(weights)@d])


def calibrated(pair, gain):
    a, d = pair
    g, h = gain
    return np.array([g*a, abs(g)*d+h*(abs(a)+d)])


def slope(banks):
    """Electric force contrast in link gain units, using every first success."""
    derivative = np.array([5, -5, 10/3, -5/4, 1/5])/STEP
    contrast = []
    for bank in banks:
        values = [decode(row["counts"])/(2*ETA) for row in bank[1:]]
        contrast.append(linear(derivative, values))
    a, d = linear(np.array([-1., 1.])/(2*FORCE), contrast)
    return np.array([a, d+33*(STEP*33)**5/(6*FORCE)])


def displacement(bank, gain):
    """An independent two-cut charge reading compared with integrated velocity."""
    velocity = [decode(row["counts"])/(2*ETA) for row in bank[:5]]
    pred = calibrated(linear(np.array([1., 4., 2., 4., 1.])*STEP/3, velocity), gain)
    pred[1] += 4*STEP*(33*STEP)**4/180
    q = [3*decode(bank[k]["position"]) for k in (0, 4)]
    return dict(observed=interval(*linear(np.array([-1., 1.]), q)), predicted=interval(*pred))


def tomography(rng, x, chance):
    """The two-link parity and all three axes of R's reference."""
    g = np.eye(2, dtype=complex)/2
    k = np.zeros((2, 2), complex)
    records, radii = [], []
    for axis in u.PAULI:
        probs = []
        for r in (-1, 1):
            for s in (-1, 1):
                y = (np.eye(4)+s*PARITY)@x@(np.eye(2)+r*axis)/4
                probs.append(np.linalg.norm(y)**2)
        n = int(rng.binomial(TRIALS, chance))
        z = rng.multinomial(n, probs)
        records.append([TRIALS-n, *z.tolist()])
        g += axis*(z@[-1, -1, 1, 1])/(2*n)
        k += axis*(z@[1, -1, -1, 1])/(4*n)
        radii.append(error(n))
    pooled = z@[-1, 1, -1, 1]/(2*n)
    k += np.eye(2)*pooled/2
    margin = max(radii)
    dg, dk = sqrt(3)*margin/2, (1+sqrt(3))*margin/4
    if np.linalg.eigvalsh(g)[0] <= dg or np.linalg.eigvalsh(k)[0] <= dk:
        return dict(counts=records, resolved=False)
    lo, hi = [eigvalsh(k+sign*dk*np.eye(2), g-sign*dg*np.eye(2)) for sign in (-1, 1)]
    return dict(counts=records, resolved=True, pooled=interval(pooled, margin/2),
                eigenvalues=np.stack((lo, hi), axis=1).tolist())


def unequal(rng, x, chance):
    """Resolve the link as well as parity on independent reference copies."""
    records, radii = [], []
    k = np.zeros((2, 2, 2), complex)
    for axis in u.PAULI:
        probs = []
        for r in (-1, 1):
            for s in (-1, 1):
                y = (np.eye(4)+s*PARITY)@x@(np.eye(2)+r*axis)/4
                probs.extend([np.linalg.norm(z)**2 for z in np.split(y, 2)])
        n = int(rng.binomial(TRIALS, chance))
        counts = rng.multinomial(n, probs)
        records.append([TRIALS-n, *counts.tolist()])
        z = counts.reshape(4, 2)
        k += ((np.array([1, -1, -1, 1])@z)/(4*n))[:, None, None]*axis
        radii.append(error(n))
    k += ((np.array([-1, 1, -1, 1])@z)/(4*n))[:, None, None]*np.eye(2)
    margin = (1+sqrt(3))*max(radii)/4
    bounds = []
    for ratio in (.076, .077, 925., 940.):
        least = np.linalg.eigvalsh((ratio*k[0]+k[1])/(ratio+1))[0]
        bounds.append([ratio, *interval(least, margin)])
    return dict(counts=records, bounds=bounds)


def report(b, incoming, back, spin, *, seed=SEED):
    rng = np.random.default_rng(seed)
    prob = float(np.linalg.norm(incoming)**2)
    x = incoming/sqrt(prob)
    app = apparatus(b)
    result = dict(seed=seed, trials=TRIALS, mid=prob, tomography=tomography(rng, x, prob))
    for label, rate in (("unit", 1.), ("half", .5)):
        clock = tally(rng, 1., np.cos(rate))
        z, e = decode(clock)
        low, high = np.arccos([z+e, z-e])
        gain = np.array([(low+high)/2, (high-low)/2])
        banks = []
        for bias in (-1, 1):
            data = list(delay(b, app, x, rate, bias))
            banks.append([probe(rng, prob, row, back, spin) for row in data])
        value = slope(banks)
        inv = calibrated(value, gain)
        mass = None if inv[0] <= inv[1] else [1/(inv[0]+inv[1]), 1/(inv[0]-inv[1])]
        result[label] = dict(clock=clock, gain=interval(*gain), banks=banks, scaled=interval(*value),
                             acceleration=interval(*inv), inertia=mass,
                             displacement=[displacement(bank, gain) for bank in banks])
    # Record which slot carried the charge after its weak sign on separate copies.
    result["marked"] = probe(rng, prob, data[0], back, spin, True)
    result["unequal"] = unequal(rng, x, prob)
    return result


def run():
    b = u.book()
    return report(b, *release(b))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
