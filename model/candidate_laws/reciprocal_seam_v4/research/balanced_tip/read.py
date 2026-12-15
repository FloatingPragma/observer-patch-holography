"""Meter the two field switches and read both ends after the same transfer."""

from itertools import product
from math import log, sqrt

import numpy as np

from ..matched_supply import catch, local_work
from ..open_guide.balance import calibrate
from . import plan
from .contact import Guide


def difference(k, weights, family):
    """Bounds for a sum of independent loaded-minus-blank indicator means."""
    w = np.asarray(weights)
    x = float((k[1]-k[0]) @ w / plan.TRIALS)
    r = sqrt(log(2*family/.01)*float(w @ w)/plan.TRIALS)+1e-8
    return x-r, x+r


def hull(intervals):
    lower, upper = zip(*intervals)
    return min(lower), max(upper)


def switch(rng, before, after, arms, cal):
    """Read each tip on a fresh copy just before the change of exterior."""
    changes = [y.squares.sum(axis=1)-x.squares.sum(axis=1)
               for x, y in zip(before.tips, after.tips, strict=True)]
    fixed, span = sum(int(a) for a, _ in changes), [int(b-a) for a, b in changes]
    actual = before.change(after)
    if not np.array_equal(fixed+before.book.occupied[:, 1::2] @ span, actual):
        raise ValueError("Missing controller work")
    p = abs(np.array(arms))**2 @ before.book.occupied[:, 1::2]
    k = rng.binomial(plan.TRIALS, np.clip(p, 0., 1.))
    work = hull(difference(k, np.array(span)*q/9, 8) for q in cal["colour"]["field"])
    return dict(common=fixed, coefficients=span, clicks=k.tolist(), excess=work)


def terminal(rng, guide, arms, side, cal):
    """Independent banks for population, odd exchange, main field and both supply links."""
    j = 0 if side == 0 else 5
    meter = guide.tips[j]
    trials = plan.TRIALS
    sign = 1-2*side
    rates, probes = [], []
    for x in arms:
        rates.append(catch.detector(guide, x, side)[-1])
        flags = local_work.instruments(guide, x, side)
        odd = flags[0 if side == 0 else 4, 0]
        # Distinguish each of the two sharp records of a link on separate copies.
        links = [meter.squares[meter.bits, i] == meter.squares[1, i] for i in (0, 2, 3)]
        probes.append([odd, *(abs(x)**2 @ mask for mask in links)])
    counts = np.array([rng.multinomial(trials, p/sum(p)) for p in rates])
    k = rng.binomial(trials, np.clip(probes, 0., 1.))
    err = 2*sqrt(log(2*8/.01)/trials)+1e-8
    q = sign*(counts[1]-counts[0]) @ np.arange(3)/trials
    a, b = q-err, q+err
    tip = difference(k, [0, sign, 0, 0], 40)
    amounts = {}
    groups = {"contact": [1, 0, 0, 0], "main": [0, 1, 0, 0],
              "supply": [0, 0, 1, 1], "work": [1, 1, 1, 1]}
    for key, mask in groups.items():
        widths = []
        for g, field in product(cal["gain"], cal["colour"]["field"]):
            w = np.r_[2*g, meter.delta[[0, 2, 3]]*field/9]
            widths.append(difference(k, w*mask, 40))
        amounts[key] = hull(widths)
    result = dict(counts=counts.tolist(), probes=k.tolist(), far=(a, b), tip=tip, **amounts)
    if a > 0 and result["work"][0] > 0:
        lo, hi = result["work"]
        result["price"] = lo/b, hi/a
    return result


def compare(rng, start, arms, forecast, port, cal):
    first, last = Guide(plan.FIRST, port), Guide(plan.SECOND, port)
    t, = {r["tick"] for r in forecast}
    mid = [first.evolve(x, j, [plan.TURN])[0] for j, x in enumerate(arms)]
    end = [last.evolve(x, j, [t-plan.TURN])[0] for j, x in enumerate(mid)]
    switches = [switch(rng, start, first, arms, cal), switch(rng, first, last, mid, cal)]
    rows = []
    for expected in forecast:
        side = expected["side"]
        r = terminal(rng, last, end, side, cal)
        passed = {key: bool(key in r and r[key][0] <= expected[key][1]
                            and r[key][1] >= expected[key][0])
                  for key in ("far", "tip", "work", "price")}
        rows.append(dict(side=side, passed=passed, **r))
    return dict(port=port, switches=switches, terminals=rows,
                fields=[[s.fields for s in tip.records] for tip in last.tips])


def replay():
    forecast = plan.forecast()
    rng = np.random.default_rng(plan.SEED)
    cal = calibrate(plan.TRIALS, rng)
    start = Guide((0,)*6)
    arms, preparation = local_work.prepare(start, (0, 0), spread=False)
    return dict(seed=plan.SEED, trials=plan.TRIALS, calibration=cal, preparation=preparation,
                forecast=forecast, first=plan.FIRST, second=plan.SECOND, turn=plan.TURN,
                readings=[compare(rng, start, arms, forecast, p, cal) for p in (3, 1, 2, 4)])
