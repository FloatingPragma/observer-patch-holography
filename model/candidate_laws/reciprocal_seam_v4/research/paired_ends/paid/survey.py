"""A finite spherical volume bound from two exit surveys and rim work."""

import argparse
import json
from math import log

import numpy as np

from . import detector as d, read, rim, source

SINES = np.arange(64, 512)/512
DEPTH = 2.
STEPS = 2048


def curves(strength, ratio):
    """Threshold-averaged bearings for the launcher, including the angular threshold."""
    return np.concatenate([rim.radial_label(a, strength, ratio, 48)
                           for a in np.split(SINES, 14)])/(2*np.arccosh(1/SINES))


def inverse(records, points):
    """Bound the decreasing inverse using only resolved sides of each measured label."""
    p, e = read.frequency(records)
    if p.shape != SINES.shape:
        raise ValueError("Incomplete rim survey")
    scale = 2*np.arccosh(1/SINES)
    lo = scale*(p-e)
    hi = scale*(p+e)
    # If depth(a) >= u, then w(u) >= a. The other inequality gives an upper bound.
    lower = np.max(np.where(lo >= points[:, None], SINES, 0.), axis=1)
    upper = np.min(np.where(hi <= points[:, None], SINES, 1.), axis=1)
    if np.any(lower > upper):
        raise read.Unresolved("Incompatible turning labels")
    return lower, upper


def survey(prices, scans, step):
    """Infer a shape, independently of the simulated lapse, optical gain and probe mass."""
    reading = rim.infer(prices, step)
    ratio = rim.divide(reading["start"], reading["mass"])
    factors = np.square(ratio)-1
    points = np.r_[np.linspace(0, DEPTH, STEPS+1), log(2)/2]
    xl, xh = inverse(scans[0], points)
    wl, wh = inverse(scans[1], points)

    def enclose(x, w, select):
        return select([x*x+k*(x*x-w*w) for k in factors], axis=0)

    dx = DEPTH/STEPS
    # In each depth cell the left endpoint bounds both profiles from above.
    low = enclose(xl[1:-1], wh[:-2], np.min)
    high = enclose(xh[:-2], wl[1:-1], np.max)
    if np.any(high < 0) or xl[-1] <= 0:
        raise read.Unresolved("Inconsistent or missing radial comparison")
    p, e = read.frequency(prices[0])
    residual = 2*(p+e)-dx*np.sum(xl[1:-1]**2)
    if residual < 0:
        raise read.Unresolved("Inconsistent optical survey")
    tail = ratio[1]**3*xh[-2]*residual
    shape = [3*dx*np.sum(np.maximum(0, low)**1.5),
             3*(dx*np.sum(high**1.5)+tail)]
    nlo = enclose(1., wh[-1]/xl[-1], np.min)
    nhi = enclose(1., wl[-1]/xh[-1], np.max)
    if nhi < 0:
        raise read.Unresolved("Impossible clock ratio")
    return dict(shape=shape, lapse=np.sqrt([max(0., nlo), nhi]), tail_bound=3*tail)


def replay():
    rng = np.random.default_rng(4077605820)
    mass = source.spectrum(8)[0]*256
    strength = .4
    rates = np.stack([curves(strength, r) for r in (0., (mass/rim.START)**2)])
    scans = np.stack((np.full(rates.shape, d.TRIALS, dtype=np.int64),
                      rng.binomial(d.TRIALS, rates)), axis=-1)
    prices = rim.replay()[1][0]["records"][:4]
    return survey(prices, scans, rim.STEP), dict(prices=prices, scans=scans)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    report, data = replay()
    print(json.dumps(dict(summary=report, records=data) if args.raw else report,
                     default=lambda x: x.tolist(), indent=2))
