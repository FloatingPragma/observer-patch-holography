"""Bound sign probabilities over causal routes through the same assigned contacts."""
import json

import numpy as np

from . import coast
from .coast import HERE, LOW, RHO, ALLOWANCE


def envelope(steady, floor=.995, ceiling=1., shortest=.84, longest=1.):
    """Per-leg upper times in a flat conformal chart, including arbitrary waits."""
    if steady.ratio != 1 or not (0 < floor <= ceiling <= 1 and .84 <= shortest <= longest <= 1):
        raise ValueError('outside the verified family')
    d = steady.right-steady.left
    square = d*d-steady.gap**2
    # The first three unscaled legs have their largest normalized duration
    # in the shortest write. Allow departure as early as the opening.
    dt, dx2 = d/shortest, square/shortest**2
    dt[:, :, 0] = 1-floor+floor*dt[:, :, 0]
    dx2[:, :, 0] *= floor**2
    # The return to the closing event is longest in the longest write.
    dt[:, :, 3] = 1-steady.left[:, :, 3]/longest
    dx2[:, :, 3] = square[:, :, 3]/longest**2
    bound = 1.002*np.sqrt(dt*dt-dx2)
    bound[:, :, 1:] *= ceiling
    return bound.ravel()


def interval(data, maximum):
    """Midpoint of the duration box and its angular error in the sign detector."""
    p, _, total = coast.propagate(data, maximum/2, np.zeros_like(maximum), LOW, RHO*LOW)
    angle = np.arcsin(np.sqrt(np.clip(p, 0., 1.)))
    radius = LOW*RHO*total/2
    lo = np.sin(np.maximum(0., angle-radius))**2
    hi = np.sin(np.minimum(np.pi/2, angle+radius))**2
    return np.maximum(0., lo-ALLOWANCE), np.minimum(1., hi+ALLOWANCE)


def score(d, lo, hi):
    # Neither choice of the numerator nor clipping uses the observed outcome.
    ref = np.clip(abs(coast.clock.amplitude(d, LOW, LOW*RHO))**2, ALLOWANCE, 1-ALLOWANCE)
    nearest = np.clip(ref, lo, hi)
    plus, minus = ref/nearest, (1-ref)/(1-nearest)
    for q in (lo, hi):
        if np.max(q*plus+(1-q)*minus) > 1+1.e-12:
            raise ArithmeticError('not conservative')
    gain = np.log(np.where(d['plus'], plus, minus))
    idx = np.flatnonzero(nearest != ref)
    panel = sorted([int(d['write'][j]), int(d['receiver'][j]), int(d['plus'][j])*2-1,
                    float(ref[j]), float(lo[j]), float(hi[j]), float(gain[j])] for j in idx)
    return dict(informative=len(panel), log_e=float(gain.sum()), rows=panel)


def result(key):
    data, charts = coast.prepare(key)
    steady = charts[1]
    broad = envelope(steady)
    for track in charts:
        if np.any(track.elapsed(1.)[0] > broad):
            raise ArithmeticError('upper duration violated')
    return dict(signs=len(data[0]), family=score(data[0], *interval(data, broad)),
                exact_chart=[dict(q=c.ratio, **score(data[0], *interval(data, c.elapsed(1.)[0])))
                             for c in charts])


if __name__ == '__main__':
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    out = {k: result(k) for k in manifest if k.startswith('L2')}
    for k, v in out.items():
        print(k, v['family']['informative'], v['family']['log_e'])
        for c in v['exact_chart']:
            print(c['q'], c['informative'], c['log_e'])
            del c['rows']
    (HERE/'detours.json').write_text(json.dumps(out, separators=(',', ':'), allow_nan=False)+'\n')
