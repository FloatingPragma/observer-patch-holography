"""Separate charge delivery from the angular excitation on each fixed load and charge."""

import json
from math import exp, log, pi, sqrt

import numpy as np

from ....electric import swap_term
from . import weak_gradient as g
from . import weak_return as delivery

m, s = g.m, g.s
SEED = 79044661258066
TRIALS = 2**59
ROUTE = g.ROUTES[-1]
R, J, Z = ROUTE[-1], ROUTE[0], ROUTE[1]


def loading():
    """First discharge one D from J and retain the complete uniform two-stock outputs."""
    q = g.opening(False)+g.graph()[2]*g.write(ROUTE)
    sites = g.graph()[0]
    if (q[sites.index(R)], q[sites.index(J)], q[sites.index(Z)]) != (-6, -3, 0):
        raise ValueError("Check delivered charges")
    return 11/12*2/12*m.branch(-2, -3)/12**2*g.field(ROUTE)["vacuum"]


def local(owner, charged):
    """Split D via one fresh Z vacancy. Return its single to a different local slot."""
    if owner not in (J, R):
        raise ValueError("Check contact")
    result = []
    for first in m.repair_terms(6, 0):
        if first.left != (4 if charged else 5):
            continue
        second = swap_term(0, first.right, first.flux)
        if second.flux or second.right:
            raise ArithmeticError("Unreturned Z")
        labels = [first.left, 5 if owner == R else 4, second.left]
        minority = 4 if owner == R else 5
        if labels[0] != minority:
            labels[0], labels[2] = labels[2], labels[0]
        result.append((tuple(labels), first.flux, float(first.amplitude)))
    return result


def vacuum(owner, charged, delay):
    """Vacuum return after one optional wait between opposite writes."""
    if not charged:
        return 1.
    kick = g.write((owner, Z))
    curl = g.graph()[3].T*kick
    low = sum(curl)**2/12
    high = (curl.dot(curl)-sum(curl)**2/3)/7
    z = 0.
    for norm, theta, omega in zip((low, high), g.light.light.THETA, g.light.light.OMEGA,
                                  strict=True):
        z += 4*np.sin(delay*theta/2)**2*float(norm)/(36*omega)
    return exp(-z)


def comparison(owner, charged, delay=0, half=False, marked=False):
    """Keep the other D,single column in its uniform mode on both timing arms."""
    raw = loading()*sum(a*a for _, _, a in local(owner, charged))/132
    x, p, y, rank = g.spectrum()
    pairs, gap = g.t.certificate(half)
    d = x[:, None]-y/(2 if half else 1)
    for i, j in pairs:
        d[i, j] = 0.
    phase = d/(6*pi)
    meter = ((np.sinc(g.TIMES*phase)/np.sinc(phase))**2 if not marked else
             np.full_like(d, 1/g.TIMES))
    prob = raw*vacuum(owner, charged, delay)*np.outer(p, rank)*meter/66**2
    return prob, float(gap)


def joint(rng, owner, charged, standard):
    p, gap = comparison(owner, charged)
    x, _, y, _ = g.spectrum()
    zero, unit = standard
    local_meter = g.t.scan(rng, x, p.sum(axis=1), zero, unit)
    neutral = g.t.scan(rng, y, p.sum(axis=0), zero, unit)

    def window(values, pilot):
        j = pilot["peaks"][0]["index"]
        p = g.response(2*values, j)  # Single-site clocks use double the sum exposure.
        return np.stack((p, 1-p), axis=1)

    labels = window(x, local_meter)
    records = window(y, neutral)
    prob = labels.T@p@records
    n = int(rng.binomial(TRIALS, prob.sum()))
    hist = rng.multinomial(n, prob.ravel()/prob.sum()).reshape(2, 2)
    for scan in (local_meter, neutral):
        scan["first"] = scan.pop("peaks")[0]
    controls = {}
    for key, half, marked in [("half", True, False), ("marked", False, True)]:
        rate = comparison(owner, charged, half=half, marked=marked)[0].sum()
        controls[key] = int(rng.binomial(TRIALS, rate))
    return dict(local=local_meter, supplier=neutral, counts=hist.tolist(), failure=TRIALS-n,
                controls=controls, gap=gap)


def radiation(rng, owner, charged, delay):
    # All local split outcomes, before the angular, X or timing selections.
    rate = loading()*sum(a*a for _, _, a in local(owner, charged))/132
    n = int(rng.binomial(TRIALS, rate))
    n0 = int(rng.binomial(n, vacuum(owner, charged, delay)))
    error = sqrt(log(8192/.01)/(2*n))+1e-8
    return dict(charged=charged, delay=delay, counts=[TRIALS-n, n-n0, n0],
                emitted=[max(0., 1-n0/n-error), min(1., 1-n0/n+error)])


def currents(owner):
    """The occupied negative flags differ between the two charges."""
    return delivery.currents(minority=owner == J)


def current_bank(rng, owner):
    """Price selected only for this subsequent local current measurement."""
    prob, _ = comparison(owner, owner == R)
    banks = 2**14
    n = int(rng.binomial(TRIALS, prob[0].sum(), banks).sum())
    # Prepare the actual lowest-price column of the selected sharp input.
    column = delivery.f.star.basis().T[:, m.w.WORDS.index(g.TRIPLE)].copy()
    column /= np.linalg.norm(column)
    op = currents(owner)[0]
    rate = float(np.linalg.norm(op@column)**2)
    hit = int(rng.binomial(n, rate))
    error = sqrt(log(8192/.01)/(2*n))+1e-8
    return dict(counts=[banks*TRIALS-n, n-hit, hit], interval=[max(0., hit/n-error), hit/n+error])


def run():
    rng = np.random.default_rng(SEED)

    def standard(value):
        data = rng.multinomial(2**42, s.kernel(value*s.N/(4*pi)))
        return s.peak(data, 2**42, single=True)[1]

    zero, one = standard(0.), standard(1.)
    calibration = zero, m.difference(one, zero)
    loaded = int(rng.binomial(TRIALS, loading()))
    rows = {}
    for owner in [R, J]:
        row = joint(rng, owner, owner == R, calibration)
        row["radiation"] = [radiation(rng, owner, c, d) for c in (True, False) for d in (0, 1, 4)]
        rows[owner] = row
    for owner in [R, J]:
        rows[owner]["current"] = current_bank(rng, owner)
    a, b = [rows[i]["local"]["first"]["price"] for i in [R, J]]
    return dict(seed=SEED, trials=TRIALS, unit=calibration[1], loading=[TRIALS-loaded, loaded],
                measured=rows, predicted_pair=[u+v for u, v in zip(a, b, strict=True)])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
