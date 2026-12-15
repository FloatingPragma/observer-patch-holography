"""Use opposite electric prices to predict the reading with a matched supply."""

from itertools import product
from math import sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..balanced_tip.contact import Tip
from ..matched_supply.rail import Rail
from ..pair_guide import plan
from ..port_crossings import occupied
from ..port_motion import handover
from . import bank, kick, reader

SEED = 1531


def transfer(middle):
    """Get both actual rail records from a reversible first-link match."""
    rail = Rail(1)
    i, k = Tip(np.arange(2), middle, 0, 3).fields
    end = rail.move(middle, i, k)
    if end is None or rail.move(end, k, i) != middle:
        raise ValueError("No matching transfer")
    return rail.states[middle], rail.states[end]


def supplied(h, count):
    """Each engaged neutral rail follows a zero-bias tip. Reverse the middle rails."""
    if count not in range(5):
        raise ValueError("Four rails available")
    result = h.copy()
    for j in range(3):
        start, end = transfer(j % 2)
        tips = slice(24*j+12, 24*j+24)
        result[tips, tips] += count*(end.cost-start.cost)*np.eye(12)/PHASE_DENOMINATOR
    return result


def predict(positive, reversed_field):
    """Use only the two motion fits. Require a common gain above both lines."""
    low = max(positive["gain"][0], reversed_field["gain"][0])
    high = min(positive["gain"][1], reversed_field["gain"][1])
    a, b = positive["price"], reversed_field["price"]
    if high < low or low <= max(a[1], b[1]) or min(a[0], b[0]) <= 0:
        raise ValueError("Incompatible motion records")
    return [g-sqrt((g-x)*(g-y)) + sign*1e-12
            for g, x, y, sign in zip((high, low), a, b, (-1, 1), strict=True)]


def price(clicks, cal, *, extra=0):
    """Each extra follower is predicted to move with the measured tip."""
    lower, upper = [], []
    for g, z in product(cal["gain"], cal["unit"]):
        w = np.array([2*g, (1-extra)*9*z]+[-9*z]*4)
        estimate = w @ clicks/reader.TRIALS
        error = reader.ERROR*sum(abs(w))+1e-8
        lower.append(float(estimate-error))
        upper.append(float(estimate+error))
    return [min(lower), max(upper)]


def meter(links, y, count, rng, cal):
    """Measure exchange, tip and each rail on independent copies of the donor."""
    odd = .5-np.vdot(y[:12], links @ y[12:]).real/5
    tip = np.linalg.norm(y[12:])**2
    # Read the low-cost end of each engaged rail. Retain the parked readings too.
    start, end = transfer(0)
    rates = [odd, tip]
    for j in range(4):
        positions = (start, end if j < count else start)
        rates.append(sum(np.linalg.norm(block)**2 for block, record in
                         zip(np.split(y, 2), positions, strict=True) if record.stocks[1] == 5))
    clicks = rng.binomial(reader.TRIALS, rates)
    return dict(clicks=clicks.tolist(), work=price(clicks, cal))


def run():
    rng = np.random.default_rng(SEED)
    law = occupied.Launch()
    emitted = law.emit(18)[1]
    rows = []
    for side in range(2):
        device = bank.Bank(side)
        raw, flags = device.inputs(emitted, law)
        # A first-link matcher fails on biased tips even at the same net price.
        base = occupied.guide(side, settings=(0, 0, 0))
        if not np.array_equal(base, device.h):
            raise ValueError("A different contact needs a fresh preparation")
        swap = handover.SWAP @ raw
        trials = {}

        def observe(count, y):
            h = supplied(base, count)
            x, ramp = bank.background(h) if count else (device.x, device.record)
            x, added, bill = bank.admit(h, x, y)
            readings = [kick.resolve(h, x, added, rng, s) for s in reader.TRAIN]
            fit = reader.infer(*(row["angle"] for row in readings))
            trials[count] = dict(ramp=ramp, admission=bill, readings=readings, fit=fit)
            return fit

        forecast = predict(observe(0, raw), observe(2, swap))
        plus, minus = (raw+swap)/2, (raw-swap)/2
        success, refusal = (float(np.linalg.norm(y)**2) for y in (plus, minus))
        kept = plus/sqrt(success)
        observe(1, kept)
        cal = plan.calibrate()
        bills = [meter(device.links, y, n, rng, cal)
                 for n, y in enumerate((raw, kept, swap))]
        extra = [price(bills[2]["clicks"], cal, extra=k) for k in (1, 2)]
        bills.extend(meter(device.links, swap, n, rng, cal) for n in (3, 4))

        # Relative to parked copies at each setting, including the refused arm.
        original = handover.mean(device.h[:24, :24], raw)
        changed = [supplied(base, n)[:24, :24] for n in range(5)]
        cost = [handover.mean(h, y) for h, y in zip(changed, (raw, plus, swap, swap, swap),
                                                   strict=True)]
        rejected = handover.mean(changed[1], minus)
        cost[1] += rejected
        rows.append(dict(side=side, selection=flags, forecast=forecast, success=success,
                         refusal=refusal, trials=trials, bills=bills, extra=extra,
                         rejected_work=rejected, change=[x-original for x in cost]))
    return dict(drop=18, seed=SEED, trials=reader.TRIALS, rows=rows)
