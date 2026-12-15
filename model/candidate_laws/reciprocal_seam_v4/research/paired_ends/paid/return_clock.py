"""A rim clock for the rest term and a carried clock for the volume."""

import argparse
import json
from math import pi, sqrt

import numpy as np

from . import detector, read, rim, source

LIMIT = 8.
SEED = 4077605824


def paths(b, strength, ratio, order):
    """Integrate both legs to first exit. Optical radius equals x in these controls."""
    if not (0 <= ratio <= .5 and 0 <= strength <= .4):
        raise ValueError("Outside comparison ball")
    z, weights = rim.rule(order)
    length = np.sqrt(1-b**2)
    target = np.hypot(b[:, None], length[:, None]*z)
    lo, hi = np.zeros_like(target), np.ones_like(target)
    for _ in range(54):
        x = (lo+hi)/2
        w = x*np.sqrt((1-ratio*rim.profile(x, strength)**2)/(1-ratio))
        lo, hi = np.where(w < target, x, lo), np.where(w >= target, x, hi)
    x = (lo+hi)/2
    h = rim.profile(x, strength)
    slope = 2*strength*x**2*(1-2*x**2)
    jacobian = 1-ratio*h*slope/(1-ratio*h**2)
    factor = 2*length[:, None]*(x/target)**2/(sqrt(1-ratio)*jacobian)
    # A clock tied to the varying mass on the flat copy follows the curved clock.
    return np.array([(factor*k) @ weights for k in (1., sqrt(ratio)*h*h, sqrt(ratio)*h)])


def rates(strength, ratio, order=96):
    """Uniform sine, twice-sine time and thrice-squared-sine bearing questions."""
    z, a = rim.rule(order)
    b = np.sin(z*pi/2)
    weights = a*(pi/2)*np.cos(z*pi/2)
    times = paths(b, strength, ratio, order)
    angles = rim.bearing(b, strength, ratio, order)
    if times.max() >= LIMIT or angles.max() >= 2*pi:
        raise ValueError("Overflow in clock or bearing")
    return np.r_[weights @ times[0]/LIMIT, times @ (2*b*weights)/LIMIT,
                 (3*b**2*weights) @ angles/(2*pi)]


def bounded(records):
    p, e = read.frequency(records)
    if np.any((p <= e) | (p+e >= 1)):
        raise read.Unresolved("Unresolved threshold")
    return np.stack((p-e, p+e), axis=-1)


def gamma(speed):
    if not 0 < speed[0] <= speed[1] < 1:
        raise read.Unresolved("No resolved subluminal speed")
    return 1/np.sqrt(1-np.square(speed))


def weigh(records, step):
    if not np.isfinite(step) or step <= 0:
        raise ValueError("An independent work step is required")
    times = bounded(records)
    if times.shape != (3, 2):
        raise ValueError("Need light and two slow comparisons")
    light, one, two = times
    speed = rim.divide(light, one)
    g, h = gamma(speed), gamma(rim.divide(light, two))
    change = h-g[::-1]
    if change[0] <= 0:
        raise read.Unresolved("Work step failed to resolve an increase")
    held = 2*h-g[::-1]
    forecast = light/np.sqrt(1-held[::-1]**-2)
    return dict(speed=speed, mass=step/change[::-1], predicted=forecast)


def volume(records, speed):
    """Lower bound for any positive lapse, upper bound for lapse in [.9,1.1]."""
    data = bounded(records)
    if data.shape != (5, 2):
        raise ValueError("Need three time means and two angle means")
    light, slow, carried, j, js = data
    u = np.asarray(speed)
    g = gamma(u)
    a = u*rim.divide(slow, light)
    d = rim.divide(js, j)
    w = u*g*rim.divide(carried, light)
    k = (u*g)**2
    excess = d[1]-3*a[0]+2
    if excess < 0:
        raise read.Unresolved("Negative squared variation")
    # g(F) = F h has maximum G. Bound its mean shortfall by the angular dispersion.
    peak = np.array([(1+x)/(2*sqrt(x)) for x in k])
    lower = 1. if k[0] <= 1 <= k[1] else min(peak)
    bias = max(abs((1-k)/(2*k)))
    cap = 1/u[0]
    spread = sqrt(excess)*(cap+1)/sqrt(cap+2)+bias
    shortage = k[1]*spread**2/lower
    low = w[0]/max(peak)
    high = (w[1]+1.1*shortage)/lower
    shape = 1.5*pi*j
    floor = shape[0]*low**3
    # The secant of N³ is an upper bound on the declared lapse interval.
    ceiling = shape[1]*(.9**3+min(.2, high-.9)*(1.1**3-.9**3)/.2)
    return dict(lower=floor, calibrated_upper=ceiling if high >= .9 and low <= 1.1 else None,
                rate=w, variation=excess)


def infer(records, step):
    booked = np.asarray(records["uniform"])
    if booked.shape != (5, 2) or records["failures"] != 0:
        raise read.Unresolved("Incomplete return panel")
    reading = weigh(booked[:3], step)
    held, missed = bounded(booked[3:])
    return dict(**reading, held=held, matches=read.intersects(held, reading["predicted"]),
                repeat_matches=read.intersects(missed, reading["predicted"]),
                volume=volume(records["survey"], reading["speed"]))


def replay():
    rng = np.random.default_rng(SEED)

    def draw(p):
        return np.stack((np.full(len(p), detector.TRIALS, dtype=np.int64),
                         rng.binomial(detector.TRIALS, p)), axis=-1)

    reports, raw = [], []
    for mass, start in ((source.spectrum(8)[0]*256, .42), (.25, .36)):
        for strength in (0., .4):
            light = rates(strength, 0.)
            first, second, third = [rates(strength, (mass/(start+j*rim.STEP))**2)
                                    for j in range(3)]
            uniform = draw([x[0] for x in (light, first, second, third, second)])
            # Couple the indistinguishable rim trials and vary only the clock.
            fixed = draw([light[1], first[1], light[4], first[4]])
            clocks = [draw([first[i]])[0] for i in (2, 3)]
            for name, clock in zip(("fixed", "varying", "co_scaled"), (*clocks, clocks[0]),
                                   strict=True):
                panel = dict(uniform=uniform, survey=np.insert(fixed, 2, clock, axis=0),
                             failures=0)
                label = dict(input=mass, strength=strength, tracer=name)
                raw.append(dict(**label, records=panel))
                reports.append(dict(**label, **infer(panel, rim.STEP)))
    return reports, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, raw = replay()
    print(json.dumps(dict(summary=reports, records=raw) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
