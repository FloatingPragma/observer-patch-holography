"""Simulated counts for the two local contact readings, including all refusals."""

import json
from math import log, sqrt

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from . import fringes as fr, source as s

SEED = 2026121505
TRIALS = 2**32
# At each arm and exterior: 2 holds x 2 exposures x 8 probabilities,
# and the two independent terminal signs after the qubit transfer.
FREQUENCIES = 2*len(s.FIELDS)*(2*2*8+2)
BOUND = sqrt(log(2*FREQUENCIES/.001)/(2*TRIALS))


def experiment(f, side, rng):
    iv = MPIntervalContext()
    iv.dps = 35
    counts = []

    def sample(p):
        if not -1e-14 <= p <= 1+1e-14:
            raise ValueError("Invalid detector probability")
        hit = int(rng.binomial(TRIALS, min(1., max(0., p))))
        counts.append(hit)
        x = hit/TRIALS
        return iv.mpf([max(0., x-BOUND-1e-14), min(1., x+BOUND+1e-14)])

    def reading(n, enabled):
        visit = ((0, None), (None, 0))[side] if enabled else (None, None)
        rates = fr.detector(fr.words(f, [visit]*n))
        rows = [sample(p) for p in rates.ravel()]
        return (rows[0]-rows[1]-rows[4]+rows[5], rows[2]-rows[3]-rows[6]+rows[7])

    def ratio(n):
        a, b = reading(n, True)
        u, v = reading(n, False)
        den = u**2+v**2
        if den.a <= 0:
            raise ValueError("Unresolved reference")
        return (a*u+b*v)/den, (b*u-a*v)/den

    def bounds(x):
        return [float(x.a)-1e-12, float(x.b)+1e-12]

    a, b = ratio(1)
    u, v = ratio(2)
    y = v-2*a*b
    if y.a <= 0:
        raise ValueError("Unresolved contact phase")
    centre = iv.atan2(y, a**2-b**2-u)/2
    c = a*iv.cos(centre)-b*iv.sin(centre)
    if c.a <= 0 or c.b >= 1:
        raise ValueError("Unresolved splitting")
    w = iv.atan2(iv.sqrt(1-c**2), c)
    paid = fr.harvest(f, side)
    success = float(abs(s.gate()[5, 0])**2)
    right = sample(success*paid["locations"][1])/success
    odd = sample(success*paid["odd"])/success
    tilt = float(s.transport(f, -3, side, None)[1, 1])
    work = tilt*right+2*s.RATE*odd
    return dict(field=f, root=s.ARM[side][0], counts=counts, phase=bounds(centre-w),
                work=bounds(work))


def run():
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=TRIALS, frequencies=FREQUENCIES, error=BOUND,
                cases=[experiment(f, side, rng) for f in s.FIELDS for side in (0, 1)])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
