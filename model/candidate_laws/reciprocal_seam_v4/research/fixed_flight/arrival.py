"""Read the same fourth link after local release, keeping every background stock."""

from math import log, sqrt

import numpy as np

from ..balanced_tip import charge
from ..port_crossings import transport
from ..port_motion import exterior, ports
from . import circuit, plan, training

SEED = 1601
STOP = 3
TRIALS = 2**36
ERROR = sqrt(log(2*1024/.01)/(2*TRIALS))+1e-8


def receiver(guide, y):
    """Translate all occupied launches to the observed A. Keep the donor references."""
    take = guide.pulse[STOP, :, :24]
    blank = np.hstack(take[:, :, 24:])
    extra = take[plan.DISTANCE//2, :, :24] @ y
    return blank @ blank.conj().T, extra @ extra.conj().T


def difference(rng, blank, extra, scale=1):
    p = float(np.trace(blank).real/scale)
    q = float(np.trace(extra).real/scale)
    clicks = rng.binomial(TRIALS, [p, p+q])
    x = float(scale*(clicks[1]-clicks[0])/TRIALS)
    return dict(clicks=clicks.tolist(), value=x, radius=2*scale*ERROR)


def colour(side, blank, extra, rng, ref, excess):
    """A colour fringe on one randomly chosen bearing, including double occupations."""
    rates = []
    for j in range(12):
        ids = np.ix_([j, 12+j], [j, 12+j])
        rates.append([exterior.distribution(blank[ids], k*extra[ids]) for k in (0, 1)])
    phases = [charge.phase(0, 3*(2*side-1)*j) for j in range(3)]
    p = np.mean(rates, axis=0) @ charge.fringes(phases)
    clicks = rng.binomial(TRIALS, p)
    units = charge.divide(exterior.reading(clicks, trials=TRIALS), ref)
    a, e = excess["value"], excess["radius"]
    return dict(clicks=clicks.tolist(), charge=charge.divide(tuple(12*t for t in units),
                                                            (a-e, a+e)))


def ordered(side, blank, extra, rng):
    gates = transport.turns(ports.links(3 if side else -3))
    p, q, r = (gates[x] for x in transport.frames()[0])
    trials = []
    paired = p @ q
    for left, right in ((r @ r, np.eye(24)), (paired, q @ p), (p @ p, p @ p),
                        (paired @ paired, np.eye(24)), (paired @ paired, r @ r)):
        arms = []
        for sign in (1, -1):
            u = (left+sign*right)/2
            arms.append(difference(rng, u @ blank @ u.conj().T, u @ extra @ u.conj().T, 24))
        trials.append(arms)
    return trials


def both(a, b, x, y):
    """Coincident occupations of the two sum outputs, one sensor on each bearing."""
    c = (a+b+x+y)/2
    # Each source admits at most one addition even with a mixed angular input.
    return float((np.linalg.det(c)-(np.linalg.det(x)+np.linalg.det(y))/4).real)


def exchange(a, x, rng):
    """Independent loaded and blank trains. Change only the second input's phase."""
    mix = np.array([[1., 1.], [1., -1.]])/sqrt(2)
    a, x = mix @ a @ mix.T, mix @ x @ mix.T
    result = []
    for sign in (1, -1):
        turn = np.diag([1, sign])
        b, y = turn @ a @ turn, turn @ x @ turn
        p = [[both(a, b, i*x, j*y) for i in (0, 1)] for j in (0, 1)]
        k = rng.binomial(TRIALS, p)
        value = (k[0, 0]+k[1, 1]-k[0, 1]-k[1, 0])/TRIALS
        result.append(dict(clicks=k.tolist(), value=float(value), radius=4*ERROR))
    return result


def run():
    rng = np.random.default_rng(SEED)
    ref = exterior.reference(rng)
    rows = []
    for side, y, _ in training.source():
        a, x = receiver(circuit.Release(circuit.route(side)), y)
        total = difference(rng, a, x, 24)
        field = colour(side, a, x, rng, ref["unit"], total)
        axes = np.hstack((np.eye(12), np.eye(12)))/sqrt(2)
        bearings = [difference(rng, u @ a @ u.T, u @ x @ u.T) for u in np.split(axes, 12)]
        read = axes[[0, np.argmin(ports.bearings() @ ports.bearings()[0])]]
        pair = exchange(read @ a @ read.T, read @ x @ read.T, rng)
        rows.append(dict(side=side, excess=total, field=field, bearings=bearings,
                         orders=ordered(side, a, x, rng), exchange=pair))
    return dict(seed=SEED, trials=TRIALS, stop=STOP, reference=ref, rows=rows)
