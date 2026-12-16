"""Infer a stationary charge price from two independent control memories."""

import json

import numpy as np
from scipy.stats import binom

from . import bath, ground, meters, supplier

SEED = 11971207
MIN_WEIGHT = .97


def bounds(line):
    return np.array([line.energy-line.loss, line.energy])


def records(line, rng, local=True, supplied=False):
    """Enclose synthetic plus counts, including every admissible excited return."""
    if supplied and not local:
        raise ValueError("The supplied phase bank uses the local launch")
    p = supplier.phase_weight(line) if supplied else meters.weight(line, local)
    estimate = bounds(line).mean()-line.booking.static[0]
    return count_ranges(p, estimate, line.loss/2, rng)


def count_ranges(p, estimate, error, rng):
    """Translate a price enclosure and a minimum weight to count rectangles."""
    if not MIN_WEIGHT <= p <= 1 or error < 0:
        raise ValueError("Launch does not have the stated line weight")
    durations = 2**np.arange(meters.LAST+1)
    # The unmeasured lines can supply an arbitrary complex amplitude of norm 1-p.
    centre = p*np.exp(-1j*durations*estimate)
    radius = 1-p + p*np.minimum(2., durations*error)
    observables = np.stack((centre.real, centre.imag), axis=1)
    prob = .5 + (observables[:, :, None]+radius[:, None, None]*np.array([-1, 1]))/4
    if np.min(prob) < 0 or np.max(prob) > 1:
        raise ValueError("Refine the energy window")
    draws = rng.random((len(durations), 2, 1))
    return binom.ppf(draws, meters.SHOTS, prob).astype(np.int64)


def read_counts(hits):
    """Decode from count intervals alone. No eigenvalue or tip reading enters."""
    if hits.shape != (meters.LAST+1, 2, 2) or not np.all(
        (0 <= hits) & (hits <= meters.SHOTS)
    ) or np.any(hits[..., 1] < hits[..., 0]):
        raise ValueError("Invalid count range")
    endpoints = 4*hits/meters.SHOTS-2
    centre = endpoints.mean(axis=2)
    radius = np.linalg.norm((endpoints[..., 1]-endpoints[..., 0])/2, axis=1)
    value, width = meters.decode(centre[:, 0]+1j*centre[:, 1], MIN_WEIGHT, radius)
    return np.array([value-width, value+width])


def static_test(data, singles):
    """Predict the full price using only separate contact readings and test fields."""
    a, b = singles
    product = np.ones(2)
    for line in singles:
        tip = line.state[1] @ line.state[1]
        product *= np.clip(tip+np.array([-line.angle, line.angle]), 0, 1)
    cross = 2*bath.CHI*(data.gradient[:, 1] @ data.gradient[:, 2])
    add = bounds(a)+bounds(b)-a.booking.static[0]
    return add, add+np.sort(cross*product)


def row(line, rng, raw=False, incoming=None):
    result = dict(line=bounds(line).tolist(), second_floor=line.second_floor,
                  residual_squared=line.residual, work=meters.work(line))
    for local, tag in ((False, "centred"), (True, "local")):
        hits = records(line, rng, local)
        bank = dict(launch_price=meters.preparation(line.booking, local)[1],
                    weight_floor=meters.weight(line, local),
                    change=read_counts(hits).tolist())
        if raw:
            bank["plus"] = hits.tolist()
        result[tag] = bank
    result["staged"] = supplier.bank(line)
    result["turn_floor"] = supplier.turn_cost(line)
    if len(line.booking.static) == 2:
        result["release"] = supplier.release(line)
    if incoming is not None:
        result["direct"] = supplier.bank(line, incoming)
    supply = records(line, rng, supplied=True)
    result["fresh"] = read_counts(supply).tolist()
    if raw:
        result["fresh_plus"] = supply.tolist()
    return result


def compare(data, g, rng, raw=False):
    singles = [ground.solve(bath.booking(data, (i,)), 10, 5, g) for i in range(2)]
    add, static = static_test(data, singles)
    joint = ground.solve(bath.booking(data, (0, 1)), 7, 5, g)
    twin = ground.solve(bath.independent(data), 7, 5, g)
    connector = data.alpha[:, 0]
    return dict(rate=g, single=[row(x, rng, raw, connector) for x in singles],
                sum_forecast=add.tolist(), static_forecast=static.tolist(),
                joint=row(joint, rng, raw, connector), separate=row(twin, rng, raw),
                shared_change=(bounds(joint)-bounds(twin)[::-1]).tolist())


def replay(raw=False):
    data = bath.field()
    rng = np.random.default_rng(SEED)
    base = bath.CHI*(data.gradient[:, 0] @ data.gradient[:, 0])
    sharp = base + data.theta @ data.alpha[:, 0]**2
    return dict(manifest_sha256=bath.source.waves.step.PIN, links=bath.LINKS,
                seed=SEED, trials=meters.SHOTS, last=2**meters.LAST,
                held=float(base), connector=float(sharp), source=supplier.initial(data),
                comparisons=[compare(data, g, rng, raw) for g in (bath.G, bath.G/2)])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="include all plus count intervals")
    print(json.dumps(replay(parser.parse_args().raw), indent=2, allow_nan=False))
