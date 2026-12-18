"""Generate the three-neighbour challenge and check its decoder against withheld work."""

from dataclasses import replace

import numpy as np

from .experiment import Setting, addresses, contrast, short_gate
from .neighbours import Calibration, Scale
from .phase import ORDER, POWER, RADIUS, SHORT_RADIUS, allowance, counts, predicted
from .words import HAND, MAX_WORD, exchange_cost


def receivers(net):
    x, a, c = addresses(net)
    b, = (int(y) for y in net.neighbours[a] if y not in (x, c))
    return a, (x, c, b)


def challenge(net, final, repair, ticks=(.011, .0095, .0125), *, star=None):
    """Use local energy differences for the unknowns, separately book the standards."""
    if len(set(final)) != 1 or final[0].word not in (0, MAX_WORD) or not final[0].counter:
        raise ValueError("Need one settled background")
    a, homes = receivers(net) if star is None else star
    q, w = final[a].counter, final[a].word
    varied = w ^ np.arange(MAX_WORD+1)
    k, ka = -q*HAND[w], -q*HAND[varied]
    load = ka-k
    h = repair.coupling
    hop = sum(exchange_cost(varied, w, weight) for weight in net.weight[a])
    # Full expectation change at A. Each incident edge is counted once.
    work = load-h/2*(ka**2-k**2+2*k*load)+2*h/3*hop

    base, reverse = np.empty((2, 3, 10))
    single = np.empty((3, 10, 10))
    tests = np.empty((len(varied), 3, 10))
    for u, (x, tick) in enumerate(zip(homes, ticks, strict=True)):
        if not tick > 0:
            raise ValueError("The local tick needs a positive duration")
        for i in range(10):
            base[u, i] = tick*contrast(net, final, repair, Setting(x, i, "base"))
            reverse[u, i] = tick*contrast(net, final, repair, Setting(x, i, "reverse"))
            for j in range(10):
                single[u, i, j] = tick*contrast(net, final, repair, Setting(x, i, "source", a, j))
            flipped = w ^ (1 << i)
            change = -q*HAND[flipped]-k
            hops = 0.
            for y, weight in zip(net.neighbours[x], net.weight[x], strict=True):
                other = varied if y == a else w
                hops = hops + exchange_cost(flipped, other, weight)-exchange_cost(w, other, weight)
            tests[:, u, i] = tick*(change*(1-h*(k+(2*k+ka)/3+change/2))+2*h/3*hops)

    for row in (base, reverse, single, tests):
        predicted(float(abs(row).max()))
    return Calibration(base, reverse, single, predicted(0.).high), tests, ticks[0]*work


def average(row):
    """Keep only the pair means, in the same layout as the full record."""
    return (row+row.take(np.arange(10) ^ 1, axis=-1))/2


def audit(net, final, repair, *, unfiltered=False):
    a, homes = receivers(net)
    ticks = (.011, .0095, .0125)
    if unfiltered:
        ticks = tuple(t*short_gate(len(final))/.0125 for t in ticks)
    cal, tests, truth = challenge(net, final, repair, ticks)
    if unfiltered:
        peak = max(float(abs(row).max()) for row in (cal.base, cal.reverse, cal.single, tests))
        cal = replace(cal, error=2*allowance(.008, SHORT_RADIUS)+1e-11*peak+1e-23)
    per_setting, radius = (ORDER, SHORT_RADIUS) if unfiltered else (2*(POWER+1), RADIUS)
    distance = cal.separation()
    means = (cal.base.size*3+cal.single.size)*per_setting
    result = {"source": a, "receivers": homes, "tick_settings": ticks, "separation": distance,
              "required": 40*cal.error+4*cal.padding(), "one_challenge_means": means,
              "shots_per_mean": counts(means, radius)}
    if distance <= result["required"]:
        masks, cost = cal.energy(tests[1])
        result.update(example_candidates=len(masks), example_energy=cost)
        return result

    # Uniform separation proves uniqueness for every allowed perturbation.
    # Check every ideal vector against its decoder and double the reading
    # radius to cover the union of possible reported energy intervals.
    differences = (cal.base-tests).reshape(len(tests), -1)
    mismatch = float(abs(cal.codes()-differences).max())
    if mismatch > cal.padding():
        raise ArithmeticError("Single-source calibration does not add")
    inverse = replace(cal, error=2*cal.error).scale()
    coarse = Scale(average(cal.base), average(cal.reverse), average(cal.single[0, :, 0]),
                   2*cal.error)
    worst = broad = 0.
    for mask, (record, value) in enumerate(zip(tests, truth, strict=True)):
        band = inverse.identified(mask, record)
        summed = coarse.weigh(average(record))
        if not (band.low <= value <= band.high and summed.low <= value <= summed.high):
            raise ArithmeticError("Missed the withheld work")
        worst = max(worst, value-band.low, band.high-value)
        broad = max(broad, value-summed.low, summed.high-value)
    few = (cal.base.size*3+10)*per_setting
    result.update(resolved=len(tests), maximum_residual=mismatch,
                  work_radius_per_tick=float(worst),
                  spin_averaged={"work_radius_per_tick": float(broad),
                                 "means": few, "shots_per_mean": counts(few, radius)})
    # One neutral clock. Compare a charged and a neutral reversal,
    # then three colour reversals and two charged weak reversals.
    result["neutral_clock"] = [
        {"settings": [i, j], "work_difference": float(truth[i]-truth[j]),
         "phase_difference": float(tests[i, 0, 8]-tests[j, 0, 8])}
        for i, j in ((64, 256), (7, 192))]
    return result
