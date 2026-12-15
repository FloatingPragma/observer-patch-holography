"""Read the line with two weak phase choices and an independent neutral calibration."""

from math import asin, cos, log, pi, sin, sqrt

import numpy as np

from . import records
from .....dynamics import Sector

ANGLE = pi/32
N = 2**18
# At both rates on both contacts, nine pilot entries, two differences,
# a Bell statistic and the exchange sign. Allocate 13 bounds per case.
RADIUS = sqrt(log(2*4*13/.01)/(2*N))


def instrument(line, first, phase):
    """Use stationarity for the unperturbed path, propagating only the changed part."""
    difference = np.exp(1j*phase)-1
    base = np.exp(-1j*line.energy)*line.state[1]
    out = base+difference*first.state[1]
    error = sqrt(2)*line.angle+line.loss+abs(difference)*first.error
    return float(np.vdot(out, out).real), float(error*(2*np.linalg.norm(out)+error))


def calibration(phase):
    """Neutral single on 1192–1236. The readout is the second word probability."""
    rail = Sector([(1192, 1236)], {1192: 4, 1236: 0}, [0])
    start = np.array([np.exp(1j*phase), 1.])/sqrt(2)
    return float(abs(rail.evolve(1, start)[1])**2)


def price_floor(signal, sine):
    """Lower bound on phase work for a nonnegative ground-state gap measure."""
    if not 0 <= sine <= 1 or not 0 <= signal <= 1:
        raise ValueError("Invalid contrast")
    return .5*(1-sqrt(1-sine**2))*asin(signal)


def infer(sample, rate):
    """Use phase and tip counts, the cut sign and an independent exchange sign."""
    delta = sqrt(2)*RADIUS
    sine = (sample["neutral"][0]-sample["neutral"][1])/N
    contrast = (sample["charged"][0]-sample["charged"][1])/N
    low, high = sine-delta, sine+delta
    if not 0 < low < high < 1:
        raise ValueError("Unresolved neutral phase")
    signal = max(0., (contrast-delta)/high)
    bell = (1+3*(sample["products"]/N-2*RADIUS))/4
    x = sample["exchange"]/N
    lower = rate*max(0., x-2*RADIUS)*(1-sqrt(1-low**2))
    upper = rate*min(1., x+2*RADIUS)*(1-sqrt(1-high**2))
    return dict(contrast_floor=signal, cut_floor=2*bell-1+signal-records.LIMIT,
                cost=[lower, upper], inferred_floor=price_floor(signal, low))


def replay(line, first, seed):
    rng = np.random.default_rng(seed)
    link, _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
    response = records.responses(link)
    p = float(line.state[1] @ line.state[1])
    hits = rng.binomial(N, p, size=(3, 3))
    pilot = records.products(rng, hits, response)
    matched = np.trace(records.frame(pilot).T @ response)/3
    x = float(2*(line.state[0] @ line.state[1]))
    phases = [-ANGLE, ANGLE]
    predictions, errors = zip(*(instrument(line, first, phi) for phi in phases), strict=True)
    sample = dict(pilot=pilot.tolist(), products=int(records.products(rng, N, 1-p+p*matched)),
                  exchange=int(records.products(rng, N, x)),
                  neutral=[int(rng.binomial(N, calibration(phi))) for phi in phases],
                  charged=[int(rng.binomial(N, q)) for q in predictions])
    work = line.g*(1-cos(ANGLE))
    return dict(tip=predictions, radius=max(errors), phase_work=work*x,
                work_error=2*work*line.angle,
                contrast=(predictions[0]-predictions[1])/sin(ANGLE),
                sample=sample, inference=infer(sample, line.g))
