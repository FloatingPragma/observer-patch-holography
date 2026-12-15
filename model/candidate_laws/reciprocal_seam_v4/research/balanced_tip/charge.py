"""An exterior colour measures mean excess charge without access to tip or home counts."""

from math import comb, log, sqrt

import numpy as np

from ...dynamics import Sector
from ..matched_supply import local_work
from . import plan
from .contact import Guide
from .driver import transpose


def phase(home, field):
    """P to D through the relay X and the far home H. Freeze the supply positions."""
    s = Sector([(0, 1), (1, 2), (2, 3)], {0: 1, 1: 0, 2: 5*home, 3: 0},
               (3, -field, 0))
    j = transpose(s, 0, 0, 3)
    if s.words[j] != (0, 0, 5*home, 1) or transpose(s, j, 0, 3) != 0:
        raise ValueError("The route marked the weighing arm")
    x = float(s.electric[j]-s.electric[0])*plan.STEP
    if abs(x) > plan.LIMIT:
        raise ValueError("Field outside the reader range")
    return x


def fringes(x):
    """Quarter turn, recombine both colour paths and report one output."""
    u = np.exp(-1j*np.outer(x, np.arange(1, plan.ORDER+1)))
    return abs(1+1j*u)**2/4


def rates(c, signals, side):
    flux = (1-2*side)*c.spine[-1 if side else 1].fields
    home = c.book.occupied[:, 10*side]
    pairs, labels = np.unique(np.column_stack((home, flux)), axis=0, return_inverse=True)
    x = [phase(*row) for row in pairs]
    return abs(np.array(signals))**2 @ fringes(x)[labels.ravel()]


def read(k):
    """Recover a bounded mean phase difference. No occupancy, field or species input."""
    n, m = plan.CHARGE_TRIALS, plan.ORDER
    w = np.array(plan.weights())
    value = float(2*(k[1]-k[0]) @ w/n)
    rem = plan.LIMIT**(2*m+1)/((2*m+1)*comb(2*m, m))
    error = 2*sqrt(log(2*3/.01)*float(w @ w)/n)+2*rem+1e-8
    return value-error, value+error


def divide(bounds, divisor):
    if divisor[0] <= 0:
        raise ValueError("No resolved scale")
    values = [x/y for x in bounds for y in divisor]
    return min(values), max(values)


def sample(measured):
    rng = np.random.default_rng(plan.CHARGE_SEED)
    n = plan.CHARGE_TRIALS
    ref = rng.binomial(n, fringes([phase(0, 0), phase(0, 1)]))
    unit = read(ref)
    start, first, last = [Guide(v) for v in ((0,)*6, plan.FIRST, plan.SECOND)]
    arms, _ = local_work.prepare(start, (0, 0), spread=False)
    tick, = {r["tick"] for r in measured["forecast"]}
    signals = []
    for j, x in enumerate(arms):
        y = first.evolve(x, j, [plan.TURN])[0]
        signals.append(last.evolve(y, j, [tick-plan.TURN])[0])
    rows = []
    regular, = [r for r in measured["readings"] if r["port"] == 3]
    for terminal in regular["terminals"]:
        side = terminal["side"]
        k = rng.binomial(n, rates(last, signals, side))
        change = divide(read(k), unit)
        size = change if side else (-change[1], -change[0])
        rows.append(dict(side=side, counts=k.tolist(), charge=change,
                         per_excess=divide(change, terminal["far"]),
                         work_per_colour=divide(terminal["work"], size)))
    return dict(seed=plan.CHARGE_SEED, trials=n, calibration=ref.tolist(), unit=unit,
                times=[plan.STEP*j for j in range(1, plan.ORDER+1)], rows=rows)
