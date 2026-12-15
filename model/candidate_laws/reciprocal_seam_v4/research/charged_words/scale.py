"""One occupied lower, one upper and no filled band or moving-law generator."""

from math import asin, atan2, cos, hypot, sin, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, WORK_PER_PHASE
from ..contact_order.work import interval
from ..paired_contacts.release import EVEN, ODD
from .clock import edge
from .source import Source


def rates(out):
    """Arrival and exchange-even flags on separate copies."""
    return np.array([abs(out[1])**2, abs(EVEN @ out)**2])


def tilt(p):
    arrival, even = p
    if not 0 < arrival <= 1 or not 0 <= even <= 1:
        raise ValueError("An occupied arrival is required")
    return (.5-even)/arrival


def direction(r):
    a = atan2(1., r)/2
    return np.array([cos(a), -sin(a)])


def error_bound(p, r):
    (l, h), (x, y) = p
    if l <= 0 or y >= .5:
        raise ValueError("Cannot resolve the stationary preparation")
    limits = (.5-y)/h, (.5-x)/l
    if not limits[0] <= r <= limits[1]:
        raise ValueError("Setting lies outside the calibration")
    # Squared sine of the error between the prepared and true axes.
    leakage = max((q-r)**2/(1+q*q)/(1+r*r) for q in limits)
    return limits, leakage


def infer(bounds, field, leak):
    """Only field, exchange and arrival reports price the occupied and parked trials."""
    (z, x, n, b, neutral) = bounds
    gain = [asin(sqrt(k)) for k in neutral]
    delta = (n[0]+b[0]-x[1], n[1]+b[1]-x[0])
    shift = [2*i*j for i in gain for j in delta]
    measured = (field*(2*z[0]-1)+min(shift), field*(2*z[1]-1)+max(shift))
    w = hypot(field, gain[1])
    correction = w*leak/(1+sqrt(1-leak))
    return dict(observed=measured, width=w*sqrt(leak),
                stationary=(measured[0], measured[1]+correction))


def scale(trials=100_000_000, seed=547, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)

    def flags(p):
        if np.max(p) > 1+1e-10 or np.min(p) < -1e-10:
            raise ValueError("Invalid binary flags")
        k = rng.binomial(trials, np.clip(p, 0., 1.))
        return k.tolist(), [interval(i, trials, risk/7) for i in k]

    report = Source().survey()
    bills = report[:, :, 0, 4]/PHASE_DENOMINATOR
    if np.any(report != report[:, :, :1]) or not np.array_equal(bills[0], bills[1]):
        raise ValueError("Require both stores to match every charged address")
    field = (bills[0, 0]-bills[0, 1])/2
    charge, neutral = edge(), edge(4)
    incoming = rates(charge.evolve(1))
    first, initial = flags(incoming)
    r = tilt(np.asarray(first)/trials)
    limits, leak = error_bound(initial, r)
    v = direction(r)
    p = [v[0]**2, abs(EVEN @ v)**2, abs(ODD @ EVEN)**2, abs(EVEN @ ODD)**2,
         rates(neutral.evolve(1))[0]]
    second, bounds = flags(p)
    # Independent generator audit. Held links are priced on both sides.
    lower = charge.work(v, [0])
    high = neutral.work(ODD, [0])
    low = neutral.work(EVEN, [0])
    guide = bills[0, 1]+(lower["total"]+low["total"])/WORK_PER_PHASE
    stores = bills[1]+high["total"]/WORK_PER_PHASE
    raw = guide-stores
    result = infer(bounds, field, leak)
    return dict(trials=trials, seed=seed, risk=risk, initial=first, flags=second,
                input=direction(r).tolist(), tilt=limits, leakage=leak, cut=int(report[0, 0, 0, 0]),
                bills=bills.tolist(), raw=raw.tolist(), mean=float(raw.mean()), lower=lower,
                supply=high, other=low, sampled=result)
