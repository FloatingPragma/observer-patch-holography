"""Calculate the fixed neutral-word challenges with vacancies and double occupations."""

from dataclasses import replace

import numpy as np

from .bank import receivers
from .coherent import PRECISION
from .neighbours import MASKS
from .occupation import CHARGE, E, MOVES, Occupations, Weigh
from .phase import counts, predicted
from .source import controls
from .words import STRENGTH


def batches(branch, size=4096):
    """Neutrality at unchanged flux is exact, since the largest change is twelve."""
    charge = MASKS @ CHARGE
    bits = MASKS.astype(int)
    for start in range(0, len(bits)**2, size):
        i, j = divmod(np.arange(start, min(start+size, len(bits)**2)), len(bits))
        if branch == "electric":
            keep = charge[i] == charge[j]
            i, j = i[keep], j[keep]
        elif branch != "global":
            raise ValueError("Unknown charge assignment")
        if len(i):
            yield bits[i], bits[j]


def work(net, x, m, h, lost, added):
    """Mean cost at a home with all its neighbours still settled."""
    load = (lost+added) @ m
    trace = load-m.sum()
    # Occupied square of each slot. A double includes both Wilson entries.
    onsite = (added-lost) @ (m*m)
    doubles = (1-lost)*added
    onsite += 2*(doubles @ np.tile(net.on_site[x], 5))
    exchange = (2*h/3)*(added @ np.tile(net.weight[x].sum(axis=(0, 2)), 5))
    return load-h/2*(trace**2-m.sum()**2-2*m.sum()*load-onsite)+exchange


def emit(net, final, repair, lost, added, ticks=(.011, .0095, .0125), *, star=None):
    """Actual incident costs for each of the 30 parity and nine transfer arms."""
    a, homes = receivers(net) if star is None else star
    m = np.array(STRENGTH)*abs(final[a].counter)
    h = repair.coupling
    phases = []
    for u, (x, tick) in enumerate(zip(homes, ticks, strict=True)):
        out = np.vstack((E, np.maximum(-MOVES, 0))) if u == 0 else E
        into = np.vstack((E, np.maximum(MOVES, 0))) if u == 0 else E
        base = work(net, x, m, h, out, into)
        slot = tuple(net.neighbours[x]).index(a)
        weight = np.kron(np.eye(5), net.weight[x, slot])
        # Only the edge to A differs from the ordinary comparison.
        cross = ((lost+added) @ m)[..., None]*((out+into) @ m)
        blocked = added @ (out @ weight).T + lost @ (into @ weight).T
        values = tick*(base-h/3*(cross+2*blocked))
        predicted(float(abs(values).max()), power=PRECISION)
        phases.append(values[..., :10])
        if u == 0:
            baseline = tick*base[10:]
            extra = values[..., 10:]
    return np.concatenate(phases, axis=-1), baseline, extra, ticks[0]*work(net, a, m, h, lost, added)


def comparison(net, final, repair, *, exhaustive=False):
    """Forecast at unchanged flux, with a different input domain on the two branches."""
    if not repair.coupling:
        return {"resolved": False}
    instrument = controls(net, final, repair)
    reader = Occupations(instrument, envelope=True)
    broad = replace(instrument, standard=replace(instrument.standard,
                                                 error=2*instrument.standard.error))
    scale = Weigh(broad)
    means = (380+30+18)*2*(PRECISION+1)
    result = {"resolved": True, "parity_radius": float(reader.parity.radius),
              "population_margin": reader.margin,
              "means": means, "shots_per_mean": counts(means)}
    # One neutral four-mode removal and its opposite double occupations.
    pair = E[0]+E[2]+E[4]+E[6]
    lost = np.vstack((pair, np.zeros(10, dtype=int)))
    added = lost[::-1]
    phases, base, extra, costs = emit(net, final, repair, lost, added)
    if not np.allclose(phases[0], phases[1], rtol=0, atol=1e-14):
        raise ArithmeticError("The vacancy and double parity records must coincide")
    ordinary, other = reader.decode(phases, base-extra)
    comparisons = []
    for before, after, actual in zip(ordinary, other, costs, strict=True):
        interval = scale(before, after)
        if not interval.low <= actual <= interval.high:
            raise ArithmeticError("The predicted cost missed the source")
        comparisons.append({"removed": before.tolist(), "new": after.tolist(),
                            "work": interval, "withheld": float(actual)})
    result["examples"] = comparisons
    if exhaustive:
        result.update(parity_phases=phases.tolist(), reference=base.tolist(),
                      transfer_phases=extra.tolist(), checked=0)
        for removed, new in batches(repair.branch):
            phases, base, extra, _ = emit(net, final, repair, removed, new)
            one, two = reader.decode(phases, base-extra)
            if not np.array_equal(one, removed) or not np.array_equal(two, new):
                raise ArithmeticError("Incorrect source identification")
            result["checked"] += len(removed)
    return result
