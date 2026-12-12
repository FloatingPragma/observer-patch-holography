"""Spectral selection and remote recoil on a star with a mobile neutral partner."""
from fractions import Fraction
from itertools import permutations
import json
from math import cos, log, sin, sqrt

import numpy as np

from . import guarded_scale as bare

LISTENERS = "afed3ccb4388221ee2297415a16efc51ed281226c7a4e32770984f75eb3f24eb"
WORDS = sorted(set(permutations((5, 5, 4, 0))))
START = WORDS.index((5, 5, 4, 0))
GROUP = np.array([bare.OCCUPIED.index(tuple(i for i, t in enumerate(w) if t == 5))
                  for w in WORDS])
STEPS = 8192
CASES = ((1., .25), (1., .625), (.5, .2), (.5, .4))
SHOTS = 2**34
# Four preparations. Three energies, six signed currents, three joint arrivals
# and two tour signs leave two extra scores apiece.
EPS = sqrt(2*log(2*len(CASES)*16/.01)/SHOTS)+1e-10


def writes(word):
    return (3*int(word[0] != 5), 3*int(word[2] == 5), 3*int(word[3] == 5))


def listeners():
    """Columns from the lead receipt. At B a vertex gradient has zero circulation."""
    bare.booking()
    data = bare.checked(bare.CATALOGUE/"listeners.json", LISTENERS)
    if data["lead"] != bare.LEAD:
        raise ValueError("Wrong listener appointment")
    one, two = [np.array(list(map(Fraction, data["arms"][k]["increments"])))
                for k in ("one", "two")]
    y, z = one/3, (two-one)/3
    table = []
    for pair in bare.OCCUPIED:
        word = next(w for w in WORDS if tuple(i for i, t in enumerate(w) if t == 5) == pair)
        a, b, d = writes(word)
        row = a*y+b*z+d*(y-z)
        if sum(row*[1, 1, 2, 1]) != 0:
            raise ArithmeticError("Fourth listener prediction failed")
        table.append(row)
    if len(set((row[1], row[2]) for row in table)) != 6:
        raise ArithmeticError("Ambiguous two-lower listener")
    return np.array(table, float)


def generator(gain):
    """No prescribed interchange phase. Every dressed swap has amplitude +1."""
    swaps = []
    h = np.diag([sum(x*x for x in writes(w))/36 for w in WORDS])
    for k, (a, b) in enumerate(bare.BRANCHES):
        swap = np.zeros_like(h)
        for i, w in enumerate(WORDS):
            f = list(writes(w))
            t = bare.swap_term(w[a], w[b], f[k])
            out = list(w)
            out[a], out[b], f[k] = t.left, t.right, t.flux
            if tuple(f) != writes(out):
                raise ArithmeticError("Inconsistent cut")
            swap[WORDS.index(tuple(out)), i] = 1
        swaps.append(swap)
        rates = np.array([gain if 5 in (w[a], w[b]) else 1. for w in WORDS])
        h += (np.eye(len(WORDS))-swap)*rates/2
    return h, swaps


def select(h, target):
    e, u = np.linalg.eigh(h)
    coeff = u[START]*((1+np.exp(1j*(target-e)))/2)**STEPS
    success = np.linalg.norm(coeff)**2
    index = np.argmax(abs(coeff))
    sine = np.linalg.norm(np.delete(coeff, index))/sqrt(success)
    if success < .01 or sine > 1e-9:
        raise ArithmeticError("Unresolved frequency selection")
    return u@coeff/sqrt(success), success, e[index], sine


def coordinate(table):
    """Decode by the second and third listeners, withhold the fourth."""
    key = {(0, 0): -1, (0, 1): 0, (1, 1): 1, (2, 0): 2, (2, -1): 1, (1, -1): 0}
    labels = [(round(3*b), round(6*c)) for _, b, c, _ in table]
    if set(labels) != key.keys():
        raise ValueError("Incomplete junction readings")
    return np.array([key[label]/2 for label in labels])


def position(state):
    return np.bincount(GROUP, abs(state)**2, minlength=6)


def measure(gain, target, rng, table, order):
    h, swaps = generator(gain)
    v, keep, energy, sine = select(h, target)
    # Calibrated phase gradient from the three local route writes.
    x = np.array([(sum(writes(w))/3-1)/2 for w in WORDS])
    v_ab = v*(GROUP == 0)
    prob_ab = np.linalg.norm(v_ab)**2
    v_ab /= sqrt(prob_ab)
    tour = np.eye(len(v))
    for k in (1, 0, 2, 1, 0, 2):
        tour = swaps[k]@tour
    # Compare the selected pair with a copy that records which neutral site held U.
    signs = [np.vdot(v_ab, tour@v_ab).real, abs(v_ab)**2@tour.diagonal()]
    # Only one of the neutral words is kept in each Kraus alternative. Sum both.
    masks = np.array([[w[i] == 4 for w in WORDS] for i in (2, 3)])
    levels, u = np.linalg.eigh(h)
    fly = (u*np.exp(-4j*levels))@u.T
    deliveries = [position(fly@v_ab), sum(position(fly@(v_ab*m)) for m in masks)]
    arms = []
    for p in (0., -1., 1.):
        launch = np.exp(1j*p*x)*v
        # Randomize the contact. Odd outcomes are scored with that bond's rate.
        # Thin charged odd flags by the calibrated gain to obtain a binary counter.
        price = 0.
        distributions = []
        for (i, j), swap in zip(bare.BRANCHES, swaps, strict=True):
            rates = np.array([gain if 5 in (w[i], w[j]) else 1. for w in WORDS])
            price += np.sum(rates*abs(launch-swap@launch)**2)/12
            out = (launch+1j*swap@launch)/sqrt(2)
            distributions.append(position(out)[order])
        arms.append(dict(odd=int(rng.binomial(SHOTS, price)),
                         after=[rng.multinomial(SHOTS, z).tolist() for z in distributions]))
        if p == 1:
            deliveries.append(position(fly@launch))
    counts = dict(tour_minus=rng.binomial(SHOTS, np.clip((1-np.array(signs))/2, 0, 1)).tolist(),
                  arms=arms, arrivals=[rng.multinomial(SHOTS, z[order]).tolist() for z in deliveries])
    # Three odd meters, nine half swaps and one kicked flight use direct selections.
    # Two tour tests and two recaptures use the AB guard as well.
    count = int(rng.negative_binomial(4*SHOTS, prob_ab))
    counts["missed_ab"] = count
    counts["rejected"] = int(rng.negative_binomial(17*SHOTS+count, keep))
    return dict(gain=gain, frequency=target, energy=energy, sine=sine, keep=keep,
                ab=prob_ab, counts=counts, **decode(counts, gain, table))

def decode(counts, gain, table):
    """Infer signed response from the receiver records alone."""
    if (table.shape != (6, 4) or not np.isfinite(table).all() or
            np.max(abs(table[:, 0])) > 1e-12 or
            np.max(abs(table@np.array([1., 1., 2., 1.]))) > 1e-12):
        raise ValueError("Inconsistent listener check")
    x = coordinate(table)
    # Which two sites reported a lower follows from the same two listener labels.
    keys = [(0, 0), (0, 1), (1, 1), (2, 0), (2, -1), (1, -1)]
    pairs = [bare.OCCUPIED[keys.index((round(3*b), round(6*c)))] for _, b, c, _ in table]
    if not np.array_equal(x, [(-int(0 in w)+int(2 in w)+int(3 in w))/2 for w in pairs]):
        raise ValueError("Inconsistent remote positions")
    plus = np.asarray([a["after"] for a in counts["arms"]])
    odd = np.asarray([a["odd"] for a in counts["arms"]])
    arrivals = np.asarray(counts["arrivals"])
    signs = np.asarray(counts["tour_minus"])
    for a, shape in ((plus, (3, 3, 6)), (odd, (3,)), (arrivals, (3, 6)), (signs, (2,))):
        if (a.shape != shape or a.dtype.kind not in "iu" or a.min() < 0 or a.max() > SHOTS or
                (a.ndim > 1 and np.any(a.sum(axis=-1) != SHOTS))):
            raise ValueError("Missing or invalid bank")
    scores = np.array([[int(b in w)-int(a in w) for w in pairs] for a, b in bare.BRANCHES])
    current = gain/4*np.sum((plus[2]/SHOTS-plus[1]/SHOTS)*scores)/2
    work = 3*((odd[2]/SHOTS+odd[1]/SHOTS)/2-odd[0]/SHOTS)
    ev, ek = 3*gain*EPS/4, 3*EPS
    if current <= ev or work <= ek:
        raise ValueError("Unresolved impulse response")
    motion = [2*sin(.5)/(current+s*ev) for s in (1, -1)]
    price = [4*(1-cos(.5))/(work+s*ek) for s in (1, -1)]
    low, high = max(motion[0], price[0]), min(motion[1], price[1])
    if low > high:
        raise ValueError("Inconsistent impulse and work")
    return dict(speed=current, work=work, inertia=[low, high], minus=(signs/SHOTS).tolist(),
                cd=(arrivals[:, pairs.index((2, 3))]/SHOTS).tolist())


def run():
    table = listeners()
    rng = np.random.default_rng(bare.LEAD+2)
    order = rng.permutation(len(table))
    return dict(listeners=table[order].tolist(), shots=SHOTS, sign_radius=EPS,
                readings=[measure(g, f, rng, table[order], order) for g, f in CASES])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
