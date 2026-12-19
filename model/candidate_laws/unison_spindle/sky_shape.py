"""What must a clock predict for the late observer's paired acoustic distances?"""
from itertools import combinations
import json

import numpy as np
from scipy.special import ndtr

from . import early_sky


def readings():
    """Use the two labelled columns independently. Their order changes at the last bin."""
    z, data, cov, m, h = early_sky.acoustic_data()
    np.testing.assert_allclose(cov, cov.T, atol=1.e-14, rtol=0.)
    np.linalg.cholesky(cov)
    if len(m) != 6 or not np.all(np.diff(z[m]) > 0):
        raise ValueError('incomplete or misaligned distances')
    unit = np.eye(len(z))
    return z[m], data, cov, unit[m], (1+z[h, None])*unit[h]


def lower_ratio(c, g, d, cov):
    """Lower Fieller endpoint. Only the lower tail at the true ratio is needed."""
    x, y = c@d, g@d
    a = y*y-16*(g@cov@g)
    b = x*y-16*(c@cov@g)
    h = x*x-16*(c@cov@c)
    if a <= 0 or y <= 0 or b*b <= a*h:
        raise ValueError('need a resolved positive denominator')
    low = (b-np.sqrt(b*b-a*h))/a
    v = c-low*g
    np.testing.assert_allclose(v@d, 4*np.sqrt(v@cov@v), atol=1.e-10, rtol=0.)
    return float(low)


def compare(z, data, cov, m, s):
    """Test every low and high pair. M is transverse and S is radial per log shift."""
    out = []
    u = np.log1p(z)
    for i, j in combinations(range(len(z)), 2):
        a, b = u[i], u[j]
        w = a*a/(2*(b-a))
        positive = (a+w)*s[i]
        negative = w*s[j]+m[i]
        c = positive-negative
        scale = positive+negative
        value = c@data
        se = np.sqrt(c@cov@c)
        floor = value-4*se
        out.append(dict(pair=[float(z[i]), float(z[j])], contrast=float(value),
                        se=float(se), lower=float(floor),
                        bend=float(12*floor/(a*a*(3*b-a))),
                        tolerance=lower_ratio(c, scale, data, cov)))
    return out


def profiles(z, transverse, radial):
    """Two positive C² radial profiles consistent with exactly the same paired readings."""
    u = np.r_[0., np.log1p(z)]
    s = np.r_[radial[0], radial]
    mean = np.diff(np.r_[0., transverse])/np.diff(u)
    correction = mean-(s[:-1]+s[1:])/2
    tilt = 64*abs(np.diff(s))+32
    # t^3 (1-t)^3 <= 1/64 and the smooth step stays in [0,1].
    floor = np.minimum(s[:-1], s[1:])+(140*np.minimum(0., correction)-tilt)/64
    if np.min(floor) <= 0:
        raise ValueError('cannot certify positive interpolants')
    mid = (15/8*np.diff(s)+np.array([[-1], [1]])*tilt/32)/np.diff(u)
    if not np.all((mid[0] < 0) & (mid[1] > 0)):
        raise ValueError('slope did not reverse')
    # One quarter of the last interval in log redshift, in the survey's D_H units.
    t = .25
    ratio = np.exp(u[-2]+t*(u[-1]-u[-2]))
    base = s[-2]+(s[-1]-s[-2])*(10*t**3-15*t**4+6*t**5)
    h = (base+(t*(1-t))**3*(140*correction[-1]+np.array([-1, 1])*tilt[-1]*(2*t-1)))/ratio
    return dict(minimum=float(floor.min()), correction=correction.tolist(),
                tilt=tilt.tolist(), mid_slopes=mid.tolist(),
                between=dict(z=float(ratio-1), radial=h.tolist()))


def report():
    z, d, cov, m, s = readings()
    rows = compare(z, d, cov, m, s)
    return dict(pairs=rows, family_bound=float(2*len(rows)*ndtr(-4)),
                profiles=profiles(z, m@d, s@d))


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
