"""Bound a common response delay with a separate calibration for every column."""
from fractions import Fraction

import numpy as np
from scipy.special import ndtri

LIMIT = 3
LENGTH = 45
Z = -ndtri(.001/(2*4))  # two sends at two stations in one comparison


def dot(x, y):
    return np.einsum('tc,tc->c', x, y)


def remove(x, direction):
    """Remove a separate multiple of the direction from each column."""
    norm = dot(direction, direction)
    coef = np.divide(dot(x, direction), norm, out=np.zeros_like(norm), where=norm > 0.)
    return x-direction*coef


def weights(left, right, reference, k):
    """Two endpoint contrasts whose interpolation kills the interpolated response."""
    a, b, c = dot(left, left), dot(left, right), dot(right, right)
    scale = a+c
    good = (scale > 1.e-16) & (a*c-b*b > 1.e-8*scale**2)
    if k in (-1, 0):
        # The response at zero delay is an endpoint. Use opposite signed duals.
        q = np.divide(1., scale, out=np.zeros_like(scale), where=good)
        if k == -1:
            q = -q
        return (b*left-a*right)*q, (c*left-b*right)*q
    # Farther away, the part perpendicular to the entire segment tests every
    # shift in it. The columns with nearly dependent endpoints contribute zero.
    first = left*good
    second = remove(right*good, first)
    v = remove(remove(reference*good, first), second)
    return v, v


def scores(background, pulse, observed, control):
    """Per segment return two scores and their 2 by 2 noise covariance."""
    if (background.shape != pulse.shape or observed.shape != pulse.shape
            or pulse.shape[0] != LENGTH+LIMIT or pulse.ndim != 2 or not 0 <= control <= 1):
        raise ValueError('incomplete waveforms or invalid control')
    base = background[:LENGTH]
    base = base-base.mean(axis=0)
    padded = np.pad(pulse, ((LIMIT, 0), (0, 0)))
    versions = []
    for delay in range(-LIMIT, LIMIT+1):
        col = padded[LIMIT-delay:LIMIT-delay+LENGTH]
        versions.append(remove(col-col.mean(axis=0), base))
    ref = versions[LIMIT]
    meter = observed[:LENGTH]
    # The control changes only the signal component of a copy of this window.
    altered = meter+control*(padded[LIMIT-1:LIMIT-1+LENGTH]-pulse[:LENGTH])
    readings = np.stack([meter.ravel(), altered.ravel()])
    pieces = []
    for k in range(-LIMIT, LIMIT):
        x, y = versions[LIMIT+k:LIMIT+k+2]
        w = np.stack(weights(x, y, ref, k)).reshape(2, -1)
        pieces.append(np.vstack([readings@w.T, 3.*(w@w.T)]))
    out = np.stack(pieces)
    if not np.isfinite(out).all():
        raise ValueError('invalid projections')
    return out


def cover(lo, hi, abc):
    """Outer cover where a quadratic is nonpositive, including isolated points."""
    a, b, c = abc  # Bernstein coefficients on [lo, hi]
    if min(abc) > 0.:
        return
    if max(abc) <= 0. or hi-lo <= 1.e-8:
        yield lo, hi
        return
    mid = (lo+hi)/2
    left, right = (a+b)/2, (b+c)/2
    centre = (left+right)/2
    yield from cover(lo, mid, (a, left, centre))
    yield from cover(mid, hi, (centre, right, c))


def invert(rows, scale, control=False):
    """One signed delay. Every sphere can have a different known conversion."""
    scale = np.asarray(scale, int)
    if (not len(rows) or rows.shape != (len(scale), 2*LIMIT, 4, 2)
            or np.any(scale < 1) or not np.isfinite(rows).all()):
        raise ValueError('invalid delay series')
    cap = Fraction(LIMIT, int(scale.max()))
    cuts = sorted({Fraction(j, int(s)) for s in set(scale) for j in range(-LIMIT, LIMIT+1)
                   if abs(Fraction(j, int(s))) <= cap})
    result = []
    for start, end in zip(cuts[:-1], cuts[1:], strict=True):
        lo, hi = float(start), float(end)
        j = np.floor((lo+hi)*.5*scale).astype(int)
        data = rows[np.arange(len(rows)), j+LIMIT]
        r = scale[:, None]*[lo, hi]-j[:, None]
        w = np.stack([1.-r, r], axis=2)
        value = np.einsum('nij,nj->i', w, data[:, int(control)])
        var = np.einsum('nij,njk,nlk->il', w, data[:, 2:], w)
        test = np.outer(value, value)-Z**2*var
        # Bias the boundaries towards retention under roundoff.
        pad = 1.e-9*(1.+abs(test).max()+Z**2*abs(var).max())
        for a, b in cover(lo, hi, test[np.triu_indices(2)]-pad):
            if result and result[-1][1] >= a:
                result[-1][1] = b
            else:
                result.append([a, b])
    return result


def compare(rows, intervals, *, scaled, control=False):
    """Four simultaneous delay sets and an outer range for the interval ratio."""
    scales = np.asarray(intervals, int) if scaled else np.ones(len(intervals), int)
    answer = {}
    ranges = {}
    for j, name in enumerate(('near', 'far')):
        estimates = [invert(rows[:, j, bit], scales, control) for bit in (0, 1)]
        answer[name] = estimates
        if all(estimates):
            x, y = estimates
            ranges[name] = np.array([y[0][0]-x[-1][1], y[-1][1]-x[0][0]])
    ratio = None
    if len(ranges) == 2:
        near, far = [np.asarray(intervals)[:, None]+scales[:, None]*ranges[tag]
                     for tag in ('near', 'far')]
        if near.min() <= 0. or far.min() <= 0.:
            raise ValueError('nonpositive corrected period')
        ratio = np.exp(np.log(far/near[:, ::-1]).mean(axis=0)).tolist()
    return dict(**answer, ratio=ratio)
