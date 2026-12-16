"""Invert moving charge counts without arm prices, neutral rates or a standing input."""

import numpy as np
from scipy.linalg import expm

from .. import motion

STOPS = 2**np.arange(7)
TIME = int(STOPS[-2])
NUMERIC = 1e-10
ROOT = np.sqrt(np.log(2/motion.RISK)/motion.COPIES)
ERR = motion.pad()+NUMERIC
SIDES = np.array([-1., 1.])


def amplitude(hits):
    return np.clip(np.sqrt(hits/motion.COPIES)+SIDES*(ROOT+NUMERIC), 0., 1.)


def observe(rng, rates):
    rates = np.asarray(rates)
    hits = motion.draw(rng, rates)
    if np.max(abs(rates-hits/motion.COPIES)) > ERR:
        raise ValueError("Check count resolution")
    return hits


def series(h, rng, neutral=False):
    """The B occupations of one singly occupied fork under free evolution."""
    states = np.array([expm(-1j*t*h)[:, 0] for t in STOPS])
    rates = abs(states[:, 1])**2
    hits = observe(rng, rates)
    for count, value in zip(hits, rates, strict=True):
        if abs(np.sqrt(count/motion.COPIES)-np.sqrt(value)) > ROOT:
            raise ValueError("Check the amplitude allowances")
    if neutral:
        return hits
    # In the charged trial the other fork is full. On the blank preparation
    # both forks are single. Read a random B on the blank for each trial.
    blank = observe(rng, rates)
    if np.max(abs(hits-blank))/motion.COPIES > 2*ERR:
        raise ValueError("The added charge changed the remaining fork")
    one = states[-2]
    continuations, work = [], []
    for phase in (1j, -1j):
        arm = one*np.array([1., phase])
        after = expm(-1j*TIME*h) @ arm
        continuations.append(abs(after[1])**2)
        work.append(np.vdot(arm, h @ arm).real-h[0, 0].real)
    return dict(loaded=hits, blank=blank, pulse=observe(rng, continuations), work=work)


def unfold(hits):
    """One-count spectral ceiling and successive ratios certify each cosine branch."""
    if len(hits) != len(STOPS):
        raise ValueError("Incomplete clock comparison")
    limit = 1.2
    bounds = []
    first = amplitude(hits[0])
    for t, count in zip(STOPS[:-1], hits[1:], strict=True):
        if first[0] <= 0 or t*limit >= np.pi/2:
            raise ValueError("An unresolved phase can fold the frequency")
        second = amplitude(count)
        cosine = second/(2*first[::-1])
        if cosine[0] > 1:
            raise ValueError("The double stop is outside the single-line family")
        interval = np.arccos(np.minimum(1., cosine[::-1]))/t
        limit = min(limit, interval[1])
        bounds.append(interval)
        first = second
    energy = np.array([max(b[0] for b in bounds), limit])
    if energy[0] <= 0 or energy[0] > limit:
        raise ValueError("No common resolved frequency")
    return energy


def invert(loaded, pulse):
    energy = unfold(loaded)
    p = amplitude(loaded[-2])
    if TIME*energy[1] >= np.pi/2:
        raise ValueError("Ambiguous continuation")
    sine = np.sin(TIME*energy)
    ratio = p/sine[::-1]
    if ratio[1] >= 1:
        raise ValueError("Unresolved diagonal price")
    absolute = energy*np.sqrt(1-ratio[::-1]**2)
    if abs(int(pulse[0])-int(pulse[1]))/motion.COPIES <= 2*ERR:
        raise ValueError("The signed response is unresolved")
    bias = absolute if pulse[0] > pulse[1] else -absolute[::-1]
    return dict(energy=energy, bias=bias, rate=ratio*energy)


def pulse_bill(estimate, loaded):
    """Mean cost at a quarter phase from measured occupations and signed bias."""
    bias, rate = estimate["bias"], estimate["rate"]
    no_pulse = amplitude(loaded[-2])**2
    common = 2*np.array([min(a*b for a in bias for b in no_pulse),
                         max(a*b for a in bias for b in no_pulse)])
    signed = rate*amplitude(loaded[-1])
    return np.array([common+signed, common-signed[::-1]])


def contains(interval, value):
    return bool(interval[0] <= value <= interval[1])


def train(plane, tree, gain, rng):
    single = tree.modes(gain, plane.rate)[1:3, 1:3]
    counts = series(single, rng)
    estimate = invert(counts["loaded"], counts["pulse"])
    bills = pulse_bill(estimate, counts["loaded"])
    for interval, value in zip(bills, counts["work"], strict=True):
        if not contains(interval, value):
            raise ValueError("Unpaid phase pulse")
    return dict(plane=plane.summary(), counts=counts, estimate=estimate, bills=bills)
