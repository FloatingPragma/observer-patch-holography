"""Paid addition and removal from the same sheet with no energy selection."""

import numpy as np

from .... import guide
from ... import spatial
from .. import Q, T, bench, store, ORIGIN
from . import FIT, PHASES, RESERVE, SPAN, TRIALS

# Cosine-squared meter on [-1, 1].
VARIANCE = 1/3-2/np.pi**2


def spectra(array, word, change):
    if change not in ("common", "flip", "slow"):
        raise ValueError("Unknown normal motion")
    angle = np.array(PHASES)+Q*np.dot(array.shift, word)
    pitch = (angle[:, None]+2*np.pi*np.arange(array.period))/array.period
    lateral = Q*np.array(word)
    normal = {"common": 1., "flip": -1., "slow": .9}[change]
    kinetic = (T*spatial.SLOPE)**2*(np.sum(np.sin(lateral)**2)+(normal*np.sin(pitch))**2)
    d = 1+(np.sum((1-np.cos(lateral))**2)+(1-np.cos(pitch))**2)/2
    # Singular values suffice because the source samples every internal seat.
    link = d[..., None, None]*np.eye(bench.DEPTH)-2*np.eye(bench.DEPTH, k=-1)
    price = (T*guide.RATE/4)*array.coupling*np.linalg.svd(link, compute_uv=False)
    return pitch, np.sqrt(price**2+kinetic[..., None])


def pointer(distance):
    """Mean log score. Check support before expanding the symmetric pointer."""
    if np.min(distance)-bench.WIDTH < 1/256 or np.max(distance)+bench.WIDTH > 256:
        raise ValueError("Signed pointer exceeds the log meter")
    return np.log(distance)-VARIANCE*(bench.WIDTH/distance)**2/2


def score(array, bands, offset, phase=0):
    p, e = bands
    if not 1 < array.separation < array.period-1:
        raise ValueError("The two sheets must be more than one hop apart")
    if np.min(e)-abs(array.fee) <= bench.WIDTH:
        raise ValueError("Stock fee crosses a band")
    gap = abs(array.fee-offset)
    distance = e-gap
    if np.any(distance <= 0):
        raise ValueError("Reference outside the common gap")
    if np.max(np.sum(distance < 1/16, axis=(1, 2))) > 1:
        raise ValueError("Multiple lines at the meter floor")
    if np.max(e)*2+bench.WIDTH >= 511:
        raise ValueError("Insufficient work range")
    weights = (1+(phase*np.exp(1j*p*array.separation)).real)[..., None]
    signed = (pointer(distance)+pointer(e+gap))/2
    # Conditional on a signed delivery. On the other half of attempts the
    # undelivered rotation has the same mean work, including disturbances.
    return np.mean(weights*signed, axis=(1, 2)), np.mean(weights*e, axis=(1, 2))


def sample(rng, values):
    score_mean, work = values
    accepted = rng.binomial(TRIALS, .5, size=score_mean.shape)
    plus = rng.binomial(accepted, (1+score_mean/SPAN)/2)
    # Separate copies for the signed and neutral work marginals.
    cost = rng.binomial(TRIALS, np.tile((work/2+1)/512, (2, 1)))
    return np.column_stack((TRIALS-accepted, accepted-plus, plus, *cost)).tolist()


def release(array, rng, change="common"):
    rest = spectra(array, (0, 0), change)
    axes = [spectra(array, word, change) for word in ((1, 0), (0, 1))]
    result = {}
    for bank, side in (("L", 1), ("R", -1)):
        result[bank] = dict(
            fit=[sample(rng, score(array, rest, w)) for w in FIT],
            check=sample(rng, score(array, rest, RESERVE)),
            surface=[sample(rng, score(array, data, 0)) for data in axes],
            across=[sample(rng, score(array, rest, 0, c)) for c in (1, -1, -1j, 1j)],
            colour=bench.survey(array, rng),
            direct=bench.sample(rng, 2*store.measures(array, side, ORIGIN, False)-1))
    return result
