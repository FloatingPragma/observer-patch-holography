"""Register pairs of observer labels and open the charged pulse records afterwards."""

import json
from math import acos, sin, sqrt

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from ....openwave.row_23 import guide_price
from ....openwave.row_30 import waves
from . import alignment as a

COPIES = 96
START = 32
LISTENERS = (1, 3, 6, 8)
FALSE = 2*2*9*2*(len(a.OPTIONS)-1)


def release(sector, ix, rng, frozen=False):
    """Evolve the uniform mixture of sharp inputs through each matching."""
    unit = np.eye(10, dtype=complex)
    tapes = np.empty((10, 87+START, COPIES), dtype=bool)
    for t in range(tapes.shape[1]):
        p = (abs(unit[ix])**2).mean(axis=1)
        if max(abs(p-.1)) > 1e-12:
            raise ValueError("Uniform charge changed")
        hits = rng.choice(10, COPIES, p=p)
        tapes[:, t] = np.arange(10)[:, None] == hits
        if not frozen:
            layer = sector.layers[t % len(sector.layers)]
            e, v = np.linalg.eigh(sector._generator(layer))
            unit = (v*np.exp(-1j*e)) @ v.conj().T @ unit
    return tapes


def align(anchor, end):
    """Reject simultaneous reports of the only lower. No clock or probability input."""
    accepted = []
    for x, v in a.OPTIONS:
        first = end[x:x+v*a.TRAIN:v]
        if not np.any(first & anchor):
            accepted.append((x, v))
    return accepted


def calibration(tapes, offsets, anchor, stride):
    here = tapes[anchor, START:START+stride*a.TRAIN:stride]
    fits = {}
    spoiled = {}
    for j, offset in enumerate(offsets):
        if j == anchor:
            continue
        there = tapes[j, START-offset:START-offset+87]
        fits[j] = align(here, there)
        spoiled[j] = align(here, np.roll(there, 1, axis=1))
    return fits, spoiled


def signal(sector, ix, offsets):
    """The terminal rates are keyed by each listener's own label."""
    strips = {}
    settings = np.zeros((10, 2), complex)
    settings[ix[4:6]] = np.array([[1., 1.], [1j, -1j]])/sqrt(2)
    for j in LISTENERS:
        strips[j] = {}
    for n in range(1, 5):
        rate = np.array([abs(sector.evolve(n, ray)[ix])**2 for ray in settings.T])
        for j in LISTENERS:
            strips[j][n-START+offsets[j]] = float(rate[0, j]-rate[1, j])
    return strips


def prices(sector, ix):
    """Use only the two first-contact rates to predict the held records."""
    launch = np.eye(10)[ix[4]]
    first = sector.evolve(1, launch)[ix]
    p = float(abs(first[5])**2)
    u = float(abs(first[4]-first[5])**2/2)
    c, g, d = guide_price.decode(p, u)
    w = sqrt(g*g+d*d/4)
    if not 0 < w < np.pi/2 or not 0 < c < 1:
        raise ValueError("Outside short positive branch")
    delta = acos(c)
    advance = 2*sqrt(p)*np.cos(w)
    return dict(p=p, odd=u, detuning=d, delta=delta, inverse_curvature=sin(delta)/p,
                forecast=[float(sign*advance*p**(n-1))
                          for sign, n in zip((-1, -1, 1, 1), (4, 2, 2, 4), strict=True)])


def readout(fits, strips):
    if any(len(choices) != 1 for choices in fits.values()):
        raise ValueError("Ambiguous clock match")
    rates = {choices[0][1] for choices in fits.values()}
    if len(rates) != 1:
        raise ValueError("Different write units")
    rows = []
    for j in LISTENERS:
        x, _ = fits[j][0]
        data = [strips[j][x+n-START] for n in range(1, 5)]
        n = next(n for n, value in enumerate(data, 1) if abs(value) > .05)
        rows.append((n, data[n-1]))
    return rows


def band(sector, ix):
    """Independent carrier returns at zero and at two nonzero envelope pitches."""
    result = []
    for k in (0., .001, .002):
        hits = waves.rates(sector, ix, k)["returns"][0]
        result.append(acos(sqrt((5*sum(hits)-1)/2)))
    small = 2*(result[1]-result[0])/.001**2
    large = 2*(result[2]-result[0])/.002**2
    return dict(angles=result, inverse_curvature=3/(4*small-large))


def intervals(sector, ix, sharp):
    """Propagate the independent ±1e-9 calibrated probability bounds."""
    iv = MPIntervalContext()
    iv.dps = 35
    eps = iv.mpf([-waves.EPS, waves.EPS])

    def summary(c, p):
        if c.a <= 0 or c.b >= 1 or p.a <= 0:
            raise ValueError("Unresolved positive gap")
        sine = iv.sqrt(1-c**2)
        delta = iv.atan2(sine, c)
        return {key: [float(value.a)-1e-12, float(value.b)+1e-12]
                for key, value in (("delta", delta), ("inverse_curvature", sine/p))}

    def cosine(k):
        values = waves.rates(sector, ix, k)["returns"][0]
        return iv.sqrt((5*sum(iv.mpf(float(x))+eps for x in values)-1)/2)

    p = iv.mpf(sharp["p"])+eps
    z = 1-2*(iv.mpf(sharp["odd"])+eps)
    home = summary(1-z**2/(2*p), p)
    zero = cosine(0.)
    remote = summary(zero, (zero-cosine(.1))/(1-iv.cos(iv.mpf(".1"))))
    return dict(contact=home, waves=remote)


def run():
    links = waves.wiring(False)
    rng = np.random.default_rng(2026121503)
    cases = []
    for field in (-1, 0):
        s, ix, _ = waves.short.alternating(links, field, waves.PATH)
        offsets = rng.integers(0, 25, size=10).tolist()
        ordinary = release(s, ix, rng)
        fixed = release(s, ix, rng, frozen=True)
        outputs = []
        for ref in (4, 5):
            for stride in (1, 2):
                fits, damaged = calibration(ordinary, offsets, ref, stride)
                stationary, _ = calibration(fixed, offsets, ref, stride)
                observed = readout(fits, signal(s, ix, offsets))
                target = {j: [(v, stride)] for j, v in enumerate(offsets) if j != ref}
                outputs.append(dict(reference=waves.PATH[ref], stride=stride, correct=fits == target,
                                    frozen=stationary == target, damaged=sum(map(len, damaged.values())),
                                    observed=observed))
        sharp = prices(s, ix)
        cases.append(dict(field=field, offsets=offsets, registration=outputs,
                          predicted=sharp, measured=band(s, ix), intervals=intervals(s, ix, sharp)))
    return dict(manifest_sha256=waves.step.PIN, holders=list(waves.PATH),
                copies=COPIES, false_bound=FALSE*.99**(16*COPIES), cases=cases)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
