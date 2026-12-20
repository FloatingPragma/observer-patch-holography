"""An absolute measurement without report counts and a separate noise check."""

import numpy as np
from scipy.special import ndtri
from scipy.stats import chi2

from . import ratio

Z = -ndtri(.5*np.exp(-ratio.LIMIT))


def cover(x, y, variance, bound):
    """Cover every b >= 0 with (x-b*y)^2 <= Z^2*(variance+b^2*bound)."""
    if not np.isfinite([x, y, variance, bound]).all() or variance <= 0 or bound <= 0:
        raise ValueError('invalid impulse or noise')
    # Parameter t=b/(1+b) also covers the infinite limit.
    c = x*x-Z**2*variance
    d = -2*(x*(x+y)-Z**2*variance)
    e = (x+y)**2-Z**2*(variance+bound)
    pad = 1.e-12*(abs(c)+abs(d)+abs(e)+1.)
    keep = []

    def split(a, b):
        left = c+a*(d+a*e)
        right = c+b*(d+b*e)
        gap = abs(e)*(b-a)**2/4
        if min(left, right) > gap+pad:
            return
        if max(left, right)+gap <= 0 or b-a <= 2.**-22:
            if keep and keep[-1][1] == a:
                keep[-1][1] = b
            else:
                keep.append([a, b])
            return
        mid = (a+b)/2
        split(a, mid)
        split(mid, b)

    split(0., 1.)
    return [[a/(1-a), b/(1-b) if b < 1 else None] for a, b in keep]


def read(interval, single_covariance, swap):
    """No clock, experiment label, companion interval or count enters here."""
    if (interval.ndim != 3 or interval.shape[1:] != (3, 3) or not len(interval)
            or single_covariance.shape != (len(interval), 3, 3)
            or not np.isfinite(interval).all()):
        raise ValueError('expected three readings per station')
    take, hold = (1, 0) if swap else (0, 1)
    selector = interval[:, take]
    lengths = np.linalg.norm(selector, axis=1)
    q = selector/np.where(lengths > 0, lengths, 1.)[:, None]
    q[lengths == 0] = [1., 0., 0.]
    held = (q*interval[:, hold]).sum(axis=1)
    x = float(held.sum())
    y = float((q*interval[:, 2]).sum())
    noise = np.einsum('ij,ijk,ik->i', q, single_covariance, q)
    if not (noise > 0).all():
        raise ValueError('missing loop calibration')
    w = float(noise.sum())
    return dict(pairs=len(interval), impulse=x, absolute=float(abs(held).sum()), force=y, bound=w,
                estimate=x/y if y > 0 and x > 0 else None,
                cover=cover(x, y, 6.*len(interval), w))


def sensitivity(reading, epsilon):
    """Outer limits with bounded, possibly different, electric corrections.

    In the positive, well-resolved case the two limiting roots increase
    with the impulse. Without that property keep the whole positive axis.
    """
    if not 0 <= epsilon < 1:
        raise ValueError('invalid correction')
    x, y = reading['impulse'], reading['force']
    if not epsilon:
        return reading['cover']
    w = reading['bound']
    if x <= 0 or y <= Z*np.sqrt(w):
        return [[0., None]]
    v = 6*reading['pairs']*(1+epsilon)**2
    d = epsilon*reading['absolute']
    lo = cover(x-d, y, v, w)[0][0] if x > d else 0.
    hi = cover(x+d, y, v, w)[-1][1]
    return [[lo, hi]]


def calibration(raw, covariance, lengths):
    """This control uses the interval lengths explicitly."""
    o, c, y = raw[:, :, 0], raw[:, :, 1], raw[:, :, 2]
    error = (o+c)/2 - lengths[None, :, None]*y
    v = 3*np.eye(3) + lengths[None, :, None, None]*covariance[:, None]
    whitened = np.linalg.solve(np.linalg.cholesky(v), error[..., None])[..., 0]
    result = {}
    for key, x in [('repeat', (o-c)/np.sqrt(12.)), ('surface', whitened)]:
        total = float(np.sum(x*x))
        p = 2*min(chi2.cdf(total, x.size), chi2.sf(total, x.size))
        result[key] = dict(total=total, df=x.size, p=float(p),
                           reject=bool(p < np.exp(-ratio.LIMIT)))
    return result
