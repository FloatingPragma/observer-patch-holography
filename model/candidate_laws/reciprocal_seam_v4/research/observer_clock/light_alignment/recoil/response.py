"""Infer a recoil spectrum from static work and the sign of a transported swap."""

import json
from math import exp

import numpy as np
from scipy.stats import beta, binom

from ..joint_price import bath, ground, supplier
from ..mobile import contact, purchases
from . import bands


TRIALS = 2**22
SEED = 12041197
BIAS = 1/432


def infer(inverse, mean_floor, second, gap):
    """Spectral probability bounds for a normalized, inelastic sign impulse."""
    if not 0 < gap < bands.LOW < bands.HIGH < mean_floor or mean_floor**2 > second:
        raise ValueError("Check spectral support and calibration")
    variance = second-mean_floor**2
    excess = mean_floor*(mean_floor*inverse-1)
    if excess <= variance/bands.LOW:
        raise ValueError("A low response remains unresolved")
    below = (excess-variance/bands.LOW)/(second*(1/gap-1/bands.LOW))
    above = (mean_floor-bands.HIGH)**2/((mean_floor-bands.HIGH)**2+variance)
    if below+above > 1:
        raise ValueError("Inconsistent moment data")
    return dict(low=below, high=above, lowest_ceiling=variance/excess,
                miss_in_million=exp(-below*10**6))


def sample(booking, rng):
    """Keep the original partner. Only the two balanced activations set the slope."""
    held = [supplier.scan(value, value, value+1/20, purchases.WEIGHT**4)["price"]
            for value in booking.static]
    detune = float(np.diff(booking.static).item()-(held[1][0]-held[0][0]))
    width = max(v[1]-v[0] for v in held)
    base = ground.solve(contact.shift(booking, detune), 10, 5)
    extra = ground.solve(contact.shift(booking, detune+BIAS), 10, 5)
    receipts = []
    for line in (base, extra):
        bill = supplier.bank(line)
        if bill["success_floor"] < .95:
            raise ValueError("Unresolved stationary line")
        receipts.append(np.array(bill["price"])+np.array([-width, width]))
    gap = contact.GAP
    if bath.threshold(contact.shift(booking, 0.))-receipts[0][1] < gap:
        raise ValueError("Recheck calibration gap")
    inverse = contact.susceptibility(*receipts, np.array([BIAS, BIAS]))
    # Negative swap frequency. Couple the two extremes to the same uniform draw.
    odd = .5-base.state[0] @ base.state[1]
    endpoints = odd+base.angle*np.array([-1., 1.])
    if not 0 < endpoints[0] <= endpoints[1] < 1:
        raise ValueError("Unresolved swap counter")
    counts = binom.ppf(rng.random(), TRIALS, endpoints).astype(int)
    q = int(counts[1])
    limit = beta.ppf(.995, q+1, TRIALS-q) if q < TRIALS else 1.
    mean_floor = 2*bath.G*(1-2*(limit+width/(gap-2*width)))
    return dict(inverse=inverse.tolist(), odd_counts=counts.tolist(),
                mean_floor=mean_floor, **infer(inverse[0], mean_floor, 4*bath.G**2, gap))


def compare():
    field = bath.field()
    rng = np.random.default_rng(SEED)
    return dict(manifest_sha256=bath.source.waves.step.PIN, seed=SEED, trials=TRIALS,
                contacts=[dict(link=link, **sample(bath.booking(field, (side,)), rng))
                          for side, link in enumerate(bath.LINKS)])


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
