"""Check the slow response by separate finite trains of electric measurements."""

from math import pi, sin

import numpy as np

from ..pair_source import loops

WIDTH = 384
POWER = 18
CUTOFF = .074
LAG = 21


def window():
    """Convolve the rectangular band with a normalized power of a squared sum."""
    mass = np.ones(1)
    for _ in range(POWER):
        mass = np.convolve(mass, np.ones(WIDTH)/WIDTH)
    auto = np.correlate(mass, mass, mode="full")[len(mass)-1:]
    return (CUTOFF/pi)*np.sinc(np.arange(len(auto))*CUTOFF/pi)*auto/auto[0]


def allowance():
    return (4/3)*(POWER*(WIDTH-1)+1)/(WIDTH*sin(.016/2))**(2*POWER)


def pulses(fixture, links):
    """Report differences on the enrolled links, using the two actual free shears."""
    curl, area = fixture
    count = POWER*(WIDTH-1)+LAG+1
    field = np.zeros((curl.shape[0], len(links)))
    field[links, np.arange(len(links))] = 1.
    flux = np.zeros((curl.shape[1], len(links)))
    reports = np.empty((count+1, len(links), len(links)))
    reports[0] = field[links]
    inward = (loops.H*curl.T).tocsr()
    outward = (loops.H*curl).tocsr()
    for stop in range(1, count+1):
        flux -= inward @ field
        field += outward @ (flux/area[:, None])
        reports[stop] = field[links]
    return reports


def taps(weights, lag):
    """Coefficients of the band times cos(lag θ) and the response drop."""
    if not 0 <= lag <= LAG:
        raise ValueError("Lag not covered by the appointments")
    cosines = np.zeros(len(weights)+LAG+1)
    i = np.arange(len(weights))
    np.add.at(cosines, abs(i-lag), weights)
    np.add.at(cosines, i[1:]+lag, weights[1:])
    # Multiply by 2-2 cos θ. C(0) is the initial reading. C(n) is
    # the mean of the readings at n-1 and n for every positive n.
    drop = 2*cosines
    drop[1:] -= cosines[:-1]
    drop[:-1] -= cosines[1:]
    drop[1] -= cosines[0]
    result = drop/2
    result[0] += drop[0]/2
    result[:-1] += drop[1:]/2
    return result


def filtered(reports):
    weights = window()
    return [np.tensordot(taps(weights, lag), reports, axes=1) for lag in (0, 1, LAG)]


def decode(zero, first, available, target, rank):
    """Use only the initial square and overlap with it."""
    vals, axes = np.linalg.eigh(zero[np.ix_(available, available)])
    if vals[-rank] <= 0:
        raise ValueError("Unresolved directions")
    dual = axes[:, -rank:]/np.sqrt(vals[-rank:])
    cross = zero[np.ix_(target, available)] @ dual
    advance = dual.T @ first[np.ix_(available, available)] @ dual
    return cross, (advance+advance.T)/2


def predict(zero, first, available, target, rank):
    """Hold out the entire target square and late lag."""
    cross, advance = decode(zero, first, available, target, rank)
    prior, current = np.eye(rank), advance
    for _ in range(1, LAG):
        prior, current = current, 2*advance @ current-prior
    return cross @ cross.T, cross @ current @ cross.T
