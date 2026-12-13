"""Interchange the moving L and a parked U without exposing the relay position."""

from itertools import permutations
import json
from math import atan2, cos, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from . import weak_scale as f

SEED = 79044661258127
H, TRACK = f.u.c.BEARINGS[2]
HOLD = 6
UPPER, LOWER = 4, 5
WORDS = tuple(permutations((*TRACK, HOLD), 2))  # L position, U position
FROM = [WORDS.index((j, HOLD)) for j in TRACK]
TO = [WORDS.index((HOLD, j)) for j in TRACK]
PHASE = np.diag(np.exp(2j*pi*f.t.X/3))


def generator():
    """Twice the sum of the three internal odd-swap projectors."""
    eye = np.eye(len(WORDS), dtype=int)
    h = np.zeros_like(eye)
    for j in TRACK:
        if tuple(sorted((j, HOLD))) not in f.u.c.CELL:
            raise ValueError("Check auxiliary contact at H")
        p = np.arange(12)
        p[j], p[HOLD] = HOLD, j
        h += eye-eye[[WORDS.index((p[l], p[u])) for l, u in WORDS]]
    return h


def crossing(gain=1, reverse=False, phase=True):
    """Three comparisons of the stock at the reserve, retaining every relay slot."""
    u = expm((-1j*pi*gain/3)*generator())
    a, b = (TO, FROM) if reverse else (FROM, TO)
    result = np.eye(3)
    for _ in range(3):
        result = u[np.ix_(b, a)]@result
        if phase:
            result = PHASE@result
        a, b = b, a
    return result


def strength(op):
    gram = op.conj().T@op
    prob = float(gram.trace().real/3)
    if not np.allclose(gram, prob*np.eye(3), atol=1e-14, rtol=0):
        raise ArithmeticError("Position-dependent acceptance")
    return prob


def impulse(stock, charge, angle):
    """Load push or charge push. The signed pointer reads thirds modulo eight."""
    if stock not in (UPPER, LOWER):
        raise ValueError("Expected a single")
    return angle*int(CHARGE_THIRDS[stock] % 8 == 5) if charge else angle


def sample(rng, x, b, spin, q, time, gain, work, upper):
    """Every sign enters the scale before the second interchange and arrival test."""
    mid = float(np.linalg.norm(x)**2)
    if upper:
        start, end = crossing(), crossing(reverse=True)
    else:
        start = end = np.eye(3)
    p, r = strength(start), strength(end)
    rows = list(f.joint(start@x, b@end, spin, q, time, gain, work))
    if abs(sum(row[0] for row in rows)-p*mid) > 1e-13:
        raise ArithmeticError("Check sign probability")
    blocks = 2048 if upper else 1
    selected = sum(map(int, rng.binomial(f.STARTS, mid, size=blocks)))
    entered = int(rng.binomial(selected, p))
    plus = int(rng.binomial(entered, rows[1][0]/(p*mid)))
    radius = (2*sqrt(log(8192/.01)/(2*entered))+1e-10)/f.CONTRAST
    value = f.t.interval((2*plus/entered-1)/f.CONTRAST, radius)
    banks = []
    for n, (prob, arrival, dist) in zip((entered-plus, plus), rows, strict=True):
        returned = int(rng.binomial(n, r))
        hits = int(rng.binomial(returned, arrival/(r*prob)))
        banks.append(dict(refused=n-returned, failed=returned-hits, **f.m.bank(rng, hits, dist)))
    return dict(missed=blocks*f.STARTS-selected, refused=selected-entered,
                signs=banks, reading=value)


def survey(rng, x, b, spin, zero, gain, stock, charge):
    pilot, (z, dz) = f.t.draw(rng, 1., cos(gain))
    clock = np.arccos([z+dz, z-dz])
    rows = dict(clock=pilot, gain=clock.tolist())

    def bank(angle):
        q = zero+impulse(stock, charge, angle)

        def at(step, work):
            return sample(rng, x, b, spin, q, step*f.t.STEP, gain, work, stock == UPPER)

        return dict(work=at(0, True), positions=[at(k, False) for k in range(4)])

    rows["idle"] = bank(0)
    for label, angle in (("pilot", f.KICK), ("held", f.CHECK)):
        pair = [bank(-angle), bank(angle)]
        rows[label] = dict(records=pair, **f.estimate(rows["idle"]["work"], pair, clock))
    return rows


def slots(rng, x, upper):
    """Two R choices on separate copies. H measures the first moving slot before pushing."""
    answers = []
    m = float(np.linalg.norm(x)**2)
    op = crossing() if upper else np.eye(3)
    p = m*strength(op)
    for axis in f.m.axes(((-3, 6, 1), (4, -5, -3)), f.u.PAULI):
        middle = int(rng.binomial(f.t.TRIALS, m))
        entered = int(rng.binomial(middle, p/m))
        projected = op@x@((np.eye(2)+axis.T)/2)
        weights = (abs(projected)**2).sum(axis=1)
        n = int(rng.binomial(entered, weights.sum()/p))
        counts = rng.multinomial(n, weights/weights.sum())
        r = sqrt(log(8192/.01)/(2*n))
        answers.append(dict(missed=f.t.TRIALS-middle, refused=middle-entered,
                            minus=entered-n, plus=counts.tolist(),
                            first=f.t.interval(counts[0]/n, r)))
    return answers


def turns():
    """Turn H around the held pole. Test only membership in the original track."""
    for rotation in f.u.c.ports.group()[:60]:
        if rotation[HOLD] == HOLD:
            yield rotation, np.eye(12)[rotation].T[np.ix_(TRACK, TRACK)]


def aperture(rng, x, b, spin, zero):
    results = []
    mid = float(np.linalg.norm(x)**2)
    for rotation, gate in turns():
        if gate.sum() != 1:
            continue
        y = gate@x
        rate = float(np.linalg.norm(y)**2)
        n = int(rng.binomial(f.STARTS, mid))
        accepted = int(rng.binomial(n, rate/mid))
        rows = list(f.joint(y, b, spin, zero, 0, 1, True))
        plus = int(rng.binomial(accepted, rows[1][0]/rate))
        banks = []
        for attempts, (p, arrival, dist) in zip((accepted-plus, plus), rows, strict=True):
            hits = int(rng.binomial(attempts, arrival/p))
            banks.append(dict(failed=attempts-hits, **f.m.bank(rng, hits, dist)))
        results.append(dict(rotation=rotation.tolist(), missed=f.STARTS-n,
                            outside=n-accepted, signs=banks))
    return results


def report(x, b, spin):
    rng = np.random.default_rng(SEED)
    mid = float(np.linalg.norm(x)**2)
    c = np.trace(x@x.conj().T, -1)/mid
    first = [f.t.draw(rng, mid, z) for z in (c.real, c.imag)]
    zero = -atan2(first[1][1][0], first[0][1][0])
    data = dict(seed=SEED, pilot=first, zero=zero, mid=mid, swaps={})
    for label, gain in (("unit", 1.), ("half", .5)):
        p = strength(crossing(gain))
        n = int(rng.binomial(f.t.TRIALS, mid))
        k = int(rng.binomial(n, p))
        data["swaps"][label] = [f.t.TRIALS-n, n-k, k]
    data["slots"] = dict(lower=slots(rng, x, False), upper=slots(rng, x, True))
    for label, stock, charge in (("lower_charge", LOWER, True),
                                 ("upper_load", UPPER, False),
                                 ("upper_charge", UPPER, True)):
        data[label] = dict(trials=f.STARTS*(2048 if stock == UPPER else 1))
        for name, gain in (("unit", 1.), ("half", .5)):
            data[label][name] = survey(rng, x, b, spin, zero, gain, stock, charge)
    data["turns"] = aperture(rng, x, b, spin, zero)
    return data


if __name__ == "__main__":
    print(json.dumps(report(*f.release()), allow_nan=False, indent=2))
