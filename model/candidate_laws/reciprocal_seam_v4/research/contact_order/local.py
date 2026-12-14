"""One occupied store slot interferes with one patch against a closed reference."""

from math import asin, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import eigh

from ..internal_charge import balance
from ..internal_charge.contacts import SITES
from ..internal_charge.recoil import QUADRATURES
from . import banks

WIDTH = 256
CENTRES = (256, 512)


def returns(s, *, site=0, odd=False, empty=False, width=WIDTH, centres=CENTRES):
    """Keep both preparations on the same local splitter, including occupied service."""
    if s.dim != 2 or not 0 <= site < SITES:
        raise ValueError("Use one selected doublet at an enrolled site")
    if abs(s.price-s.store) > 1e-12:
        raise ValueError("The reference needs matched electric bills")
    if min(centres) < width-1 or width < 1:
        raise ValueError("Negative delay")
    ref = np.empty((s.h.shape[0], 0)) if empty else banks.occupied(s)[0]
    # The reference lacks one parked spin. Each run has the same total charge,
    # with a compensating spin held outside the two interfering paths.
    x = 2*(site + SITES*int(odd))
    n = len(ref)
    columns = np.pad(ref, ((0, 1), (0, 1)))
    columns[-1, -1] = 1.
    columns[[x, n]] = np.array([[1., 1.], [-1., 1.]]) @ columns[[x, n]]/sqrt(2)
    price = s.store+s.cost+sum(balance.supply(0))
    energies, u = eigh(s.h.toarray())
    answer = []
    for t in centres:
        delays = t+np.arange(1-width, width)
        weights = (width-abs(delays-t))/width**2
        detector = (np.exp(-1j*np.outer(delays, energies-price))*u[x]) @ (u.conj().T @ columns[:-1])
        amplitude = (columns[-1]+QUADRATURES.conj()[:, None, None]*detector)/sqrt(2)
        p = abs(amplitude)**2
        answer.append([p[:, :, :m].sum(axis=-1) @ weights for m in (-1, None)])
    return np.array(answer)


def read(reports, error, *, width=WIDTH, centres=CENTRES, band=.01):
    """Keep every unresolved frequency outside one radian as a possible contaminant."""
    p = np.asarray(reports)
    if p.shape != (2, 2, 4) or error <= 0 or np.any(~np.isfinite(p)):
        raise ValueError("Require the two occupied banks at both delay centres")
    if np.min(p) < -error or np.max(p) > 1+error:
        raise ValueError("Invalid binary rates")
    gap = centres[1]-centres[0]
    if width < 1 or gap <= 0 or band <= 0 or gap*band >= pi:
        raise ValueError("Unresolved alias")
    z = (p[:, 1]-p[:, 0]) @ QUADRATURES
    leakage = 1/(width*sin(.5))**2
    radius = leakage + 4*sqrt(2)*error
    if np.min(abs(z)) <= radius:
        raise ValueError("No resolved local line")
    angle = np.angle(z[0]*z[1].conjugate())
    bound = sum(asin(radius/abs(x)) for x in z)
    if abs(angle)+bound >= pi or abs(angle)-bound > gap*band:
        raise ValueError("Outside the signed frequency band")
    return dict(energy=(float((angle-bound)/gap), float((angle+bound)/gap)),
                leakage=leakage, contrast=abs(z).tolist())


def sample(s, trials=100_000_000, seed=311, risk=.01):
    """Random delays are drawn independently for each binary measurement."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    guard = 1e-10
    error = sqrt(log(2*32/risk)/(2*trials)) + guard
    window = dict(width=64, centres=(64, 128)) if s.signed else {}
    band = .04 if s.signed else .01
    result = dict(trials=trials, risk=risk, seed=seed, band=band, window=window)
    for name in ("plus", "minus"):
        reports = returns(s, odd=name == "minus", **window)
        fit = read(reports, guard, band=band, **window)
        hits = rng.binomial(trials, reports)
        result[name] = dict(rates=reports.tolist(), hits=hits.tolist(), ideal=fit,
                            sampled=read(hits/trials, error, band=band, **window))
    return result
