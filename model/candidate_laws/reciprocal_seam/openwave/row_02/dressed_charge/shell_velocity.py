"""Read a necessary mass-shell test from the existing charged recoil counts."""

import argparse
from fractions import Fraction
import json
from math import asin, exp, factorial, sqrt

import numpy as np

from . import fork, recoil_clock

SEED = 2669335
V_ERROR = .0031
FREQUENCY_ERROR = .00002


def errors():
    """Union over all 48 settings including the half-gain control and partner."""
    d = FREQUENCY_ERROR
    edge = 4*sqrt(2)*4**28/factorial(28)/(1-4/29)
    # A conservative allowance for normalized two-entry readouts.
    pad = 1e-10
    angle = asin(sqrt(2)*(d+pad)/.012)/2
    return dict(failure=96*exp(-2*recoil_clock.SHOTS*d*d), edge=edge, angle=angle,
                kinetic=(asin(2*angle**2+pad) + asin(2*sqrt(2)*d/.999))/3,
                velocity=2*angle+33*d+pad)


def reversed_order(first, second):
    """Positive margins require both orderings to be resolved at once."""
    if min(first['kinetic'], second['kinetic']) <= recoil_clock.K_ERROR:
        raise ValueError('Unresolved kinetic increment')
    return dict(energy_rise=second['kinetic']-first['kinetic']-2*recoil_clock.K_ERROR,
                speed_fall=abs(first['velocity'])-abs(second['velocity'])-2*V_ERROR)


def expansion(m, j):
    """Rational Taylor coefficients of squared speed in kinetic energy K."""
    a, b, c = 2*j**2/m, -4-3*j**2/m**2, 4/m+4*j**2/m**3
    rest = -3*a/(2*b)
    speed_squared = a*rest/2
    return dict(guide=(a, b, c), inertia=2/a, rest=rest, speed_squared=speed_squared,
                cubic_difference=c-4*speed_squared/rest**3)


def run():
    stats = errors()
    if not (stats['failure'] < .01 and stats['edge'] < 1.6e-12
            and stats['kinetic'] < recoil_clock.K_ERROR and stats['velocity'] < V_ERROR):
        raise ValueError('Recheck precision before applying the test')
    meter = recoil_clock.Meter(np.random.default_rng(SEED))
    readings = recoil_clock.run(meter)
    if meter.settings != 48:
        raise ValueError('The counting budget has changed')
    results = []
    for gain in (1., .5):
        rows = [dict(holds=r['holds'], kinetic=r['kinetic'], velocity=r['velocity'])
                for r in readings if r['gain'] == gain]
        if [r['holds'] for r in rows] != [1, 9, 18]:
            raise ValueError('Wrong preparation')
        margins = reversed_order(*rows[1:])
        results.append(dict(gain=gain, readings=rows, margins=margins,
                            excludes_common_shell=min(margins.values()) > 0,
                            expansion=expansion(Fraction(1, 24), Fraction(gain))))
    return dict(manifest_sha256=fork.MANIFEST_SHA, seed=SEED, accepted_per_setting=recoil_clock.SHOTS,
                settings=meter.settings, rejected=meter.failures, errors=stats, results=results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', help='Optional electric observations directory for manifest audit')
    args = parser.parse_args()
    if args.archive:
        fork.source(args.archive)
    print(json.dumps(run(), default=str, allow_nan=False, indent=2))
