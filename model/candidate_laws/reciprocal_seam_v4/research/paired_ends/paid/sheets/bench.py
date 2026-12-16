"""Generate one-mark returns and the boundary switch work on fresh copies."""

from dataclasses import dataclass

import numpy as np

from ... import guide
from .. import spatial
from ..detector import TRIALS
from ..packet.bank import profile
from . import DIAL, DIRECTION, FIT, HELD, ORIGIN, Q, SURVEY, T

SEED = 4077605830
CHANGES = ("common", "slip", "slow", "flip", "original")
DEPTH = 8
WIDTH = 1e-5


@dataclass(frozen=True)
class Array:
    period: int = 124
    shift: tuple = (51, -34)
    separation: int = 47
    fee: float = .09
    coupling: float = 1.

    def phases(self, word, slip=False):
        a, b, c = word
        x, y = self.shift
        angle = DIAL*c + (0 if slip else Q*(a*x+b*y))
        return (2*np.pi*np.arange(self.period)+angle)/self.period


def sample(rng, contrast):
    """Binary comparison, with zero signed mean on unused branches."""
    p = (1+np.asarray(contrast))/2
    if not np.all((p >= -1e-12) & (p <= 1+1e-12)):
        raise ValueError("Nonphysical contrast")
    yes = rng.binomial(TRIALS, np.clip(p, 0, 1))
    return np.stack((np.full_like(yes, TRIALS), yes), axis=-1).tolist()


def window(x):
    """Sixteen centred uniform delays, each in steps of two counts."""
    return (np.sinc(x/np.pi)/np.sinc(x/(T*np.pi)))**16


def colour(array, word):
    p = array.phases(word)
    x = T*np.arcsin(np.sin((p-np.pi)/2)/np.sqrt(2))
    w = window(x)
    return np.array([w.mean(), w @ np.cos(2*x)/array.period,
                     w @ np.cos(p*array.separation)/array.period,
                     w @ np.sin(p*array.separation)/array.period])


def survey(array, rng):
    plane = [2*spatial.colour(Q, T//2)-1 for _ in range(2)]
    scores = [colour(array, w) for w in SURVEY]
    return dict(axes=sample(rng, plane), normal=sample(rng, np.array(scores)[:, :2]),
                cross=sample(rng, [scores[0][2], scores[1][3]]))


def bands(array, word, change):
    """Diagonalize the internal reversal of the full paid generator."""
    if change not in CHANGES:
        raise ValueError("Unknown motion")
    p = array.phases(word, change == "slip")
    k = np.column_stack((np.tile(Q*np.array(word[:2]), (len(p), 1)), p))
    v = guide.RATE/2 if change == "original" else spatial.SLOPE
    normal = {"slow": .9, "flip": -1}.get(change, 1.)
    y = T*v*np.sin(k)*[1, 1, normal]
    d = 1+np.sum((1-np.cos(k))**2, axis=1)/2
    link = d[:, None, None]*np.eye(DEPTH)-2*np.eye(DEPTH, k=-1)
    lam, modes = np.linalg.eigh(link[:, :, ::-1])
    rest = T*guide.RATE*array.coupling*lam/4
    energy = np.hypot(rest, np.linalg.norm(y, axis=1)[:, None])
    weight = (profile(DEPTH) @ modes)**2/array.period
    return p, weight, energy, rest, y


def accounts(weight, energy, fraction, fee):
    """Unconditional contributions of transfer and blocked rotation."""
    added = weight*fraction
    other = weight-added
    a, b = added.sum(), other.sum()
    debit = np.sum(added*(energy+fee))
    failed = b*np.sum(added*energy)+a*np.sum(other*energy)
    return np.array([a, b*b, a*b, debit, failed, debit+failed])


def meter(loss):
    """Conditional work pass probability and two bounded work quadratures."""
    nodes, amounts = np.polynomial.legendre.leggauss(16)
    amounts *= np.cos(np.pi*nodes/2)**2
    reading = loss[:, :, None]+WIDTH*nodes
    selected = window(reading)
    return selected @ amounts, (selected*np.exp(1j*reading)) @ amounts


def work(array, word, side, change, unit=1):
    """One unit turn with a filled or empty zero-price outside port."""
    p, weight, energy, rest, y = bands(array, word, change)
    fee = side*array.fee
    share = (1+rest/energy)/2
    report = accounts(weight, energy, share, fee)
    phasor = weight*meter(unit*(energy+fee))[1]
    line = np.sum(share*phasor)
    cross = np.sin(p*array.separation) @ (share*phasor.real).sum(axis=1)
    spin = (1+side*y.T[:, :, None]/energy)/2
    signs = np.stack((spin, 1-spin), axis=1)
    counts = np.sum(signs*phasor.real, axis=(-1, -2))
    return np.r_[line.real, line.imag, cross, counts.ravel()], report


def release(array, rng, side, change="common"):
    if side not in (-1, 1):
        raise ValueError("Select L or R")
    out = dict(side=side, survey=survey(array, rng), fit=[], held=[], balance=[])
    for w in FIT+HELD:
        score, bill = work(array, w, side, change)
        if w in FIT:
            out["fit"].append(sample(rng, score[:2]))
        else:
            out["held"].append(sample(rng, score))
        # Measure the work even on neutral outcomes. The contrast is scaled by 512.
        out["balance"].append(sample(rng, np.r_[2*bill[:3]-1, bill[3:]/512]))
    return out
