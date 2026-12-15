"""B compares phases on its own two seats after removing one lower to A."""

from math import log, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..native_pairs import cable, clocks
from . import remote_plan as plan
from .machine import Machine
from .rail import supply


def hold(f, mask, other):
    # Both arms have a lower at A0. The remaining lower at B occupies home or tip.
    device = Machine(2, 0, f, other=other)
    paid = device.electric(mask)[device.book.labels[[5, 9]]]
    local = cable.arm(5, -3-other).electric.copy()
    if mask & 2:
        rail = supply(1, -other)
        local += np.array([s.cost for s in reversed(rail.states)])/PHASE_DENOMINATOR
    if abs(np.diff(local)[0]-np.diff(paid)[0]) > 1e-12:
        raise ValueError("The local and joint field accounts disagree")
    home, tip = np.exp(-1j*np.outer(local, clocks.WAITS))
    return np.clip(np.column_stack((abs(home+tip)**2, abs(home-1j*tip)**2))/4, 0., 1.)


def compare(forecast):
    rng = np.random.default_rng(plan.LOCAL_SEED)
    rates = 2*len(clocks.WAITS)*len(plan.SETTINGS)
    error = sqrt(log(2*rates/.01)/(2*plan.TRIALS))+1e-7
    rows = []
    for trial, (f, mask, other) in enumerate(plan.SETTINGS):
        k = rng.binomial(plan.TRIALS, hold(f, mask, other))
        reading = clocks.phase(k, plan.TRIALS, error)
        expected = forecast["rows"][trial]
        if trial != expected["trial"]:
            raise ValueError("Unmatched forecast")
        a, b = expected["remote"]
        rows.append(dict(trial=trial, field=f, mask=mask, other=other, hits=k.tolist(),
                         reading=reading, agreed=bool(a <= reading[1] and b >= reading[0])))
    return dict(seed=plan.LOCAL_SEED, trials=plan.TRIALS, error=error, rows=rows)
