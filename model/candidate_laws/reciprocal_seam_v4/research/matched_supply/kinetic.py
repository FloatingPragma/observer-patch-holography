"""Interrogate the uniform and odd charged returns on the same pair of A receivers."""

from math import sqrt

import numpy as np

from ..native_pairs import clocks, visit
from ..open_guide import balance, return_clock
from . import kinetic_plan as plan
from .machine import Machine


def port(f, mask, hand):
    if mask & 1:
        x = np.ones(2)/sqrt(2)
    else:
        x = visit.prepare(f)[0]
    return np.concatenate([x, np.zeros(2), hand*x])/sqrt(2)


def creation(a, b, mode):
    """Expand a fermionic insertion on arbitrary physical occupations, with its adjoint."""
    result = np.zeros((len(b.words), len(a.words)), complex)
    for i, z in enumerate(mode):
        empty = a.occupied[:, i] == 0
        target = b.labels[a.words[empty] | (1 << i)]
        count = a.occupied[empty, :i].sum(axis=1)
        result[target, np.flatnonzero(empty)] = z*(1-2*(count % 2))
    return result


def rates(f, mask, hand, other=None):
    arms = [Machine(2, n, f, phase=plan.phase(), other=other) for n in (0, 1)]
    a, b = [m.book for m in arms]
    offer = creation(a, b, port(f, mask, hand))
    x = np.zeros(len(a.words), complex)
    x[a.labels[12]] = 1.
    y = offer @ x
    # Compare against a preparation by physical contact rotations.
    original = np.zeros(len(b.words), complex)
    original[b.labels[[13, 14]]] = sqrt(2)*port(f, mask, hand)[:2]
    if np.linalg.norm(balance.split(b, original, -hand)-y) > 1e-10:
        raise ValueError("The launch needs another spatial mode")

    def evolve(device, initial):
        e, v = np.linalg.eigh(device.generator(mask).toarray())
        u = np.exp(-1j*np.outer(clocks.WAITS, e))
        return (u*(v.conj().T @ initial)) @ v.T

    blank = evolve(arms[0], x)
    charged = evolve(arms[1], y)
    added = blank @ offer.T
    removed = charged @ offer.conj()
    stay = 1-(abs(added)**2).sum(axis=1)
    back = (abs(removed)**2).sum(axis=1)
    interference = (added.conj()*charged).sum(axis=1)
    p = (1+stay+back)[:, None]/4+(interference[:, None]*return_clock.SETTINGS).real/2
    if np.min(p) < -1e-8 or np.max(p) > 1+1e-8:
        raise ValueError("Invalid coherent return")
    return np.clip(p, 0., 1.)


def read(k, leakage, error=plan.ERROR):
    z = (k[:, ::2]-k[:, 1::2])/plan.TRIALS
    # Each difference is a measured signed component. Map back to cosine and sine rates.
    return clocks.phase((z+1)/2, 1, error+leakage)


def sample(predicted):
    rng = np.random.default_rng(plan.SEED)
    k = predicted["dial"]["impulse"]
    out = []
    for r in predicted["rows"]:
        f, mask = r["field"], r["mask"]
        hits = [rng.binomial(plan.TRIALS, rates(f, mask, h)) for h in (1, -1)]
        rest = read(hits[0], 1e-9)
        row = dict(field=f, mask=mask, hits=[a.tolist() for a in hits], static=rest)
        if mask == 7:
            # The odd return splits equally into opposite lines when both prices vanish.
            z = (hits[1][:, ::2]-hits[1][:, 1::2])/plan.TRIALS
            t = np.array(clocks.WAITS)
            radius = 2*plan.ERROR+t*(k[1]-k[0])/2
            if (np.any(abs(z[:, 0]-np.cos(t*sum(k)/2)) > radius)
                    or np.any(abs(z[:, 1]) > 2*plan.ERROR)):
                raise ValueError("Split lines miss the neutral calibration")
            row["split"] = z.tolist()
        else:
            moving = read(hits[1], (.0007/.012)**2+1e-9)
            inferred = plan.invert(rest, moving, k)
            row.update(moving=moving, inferred=inferred)
        out.append(row)
    return dict(seed=plan.SEED, trials=plan.TRIALS, error=plan.ERROR, rows=out)
