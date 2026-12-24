"""Field intervals without forecasting a waveform or borrowing any hand readings."""
import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.linalg import solve_banded
from scipy.sparse import csr_matrix, diags
from scipy.special import ndtri

from ...unison_loom import balance
from . import gain

Z = -ndtri(.001/(2*len(gain.GROUPS)))


def instruments(rows, b, use):
    """Sort by contact. Keep electric and loop errors on their own input coordinates."""
    index = np.flatnonzero(use)
    index = index[np.lexsort((rows['time'][index], rows['edge'][index]))]
    t, e = rows['time'][index], rows['edge'][index]
    same = np.diff(e) == 0
    if not len(e) or np.any(same & (np.diff(t) == 0)):
        raise ValueError('missing or repeated contact')
    x = (rows['opening'][index]+rows['closing'][index])/2
    y = rows['force'][index]
    off = -1.5*(same & (np.diff(t) == 1))
    main = np.full(len(t), 3.)
    cx = diags([off, main, off], [-1, 0, 1], format='csr')
    inverse_x = solve_banded((1, 1), np.stack([np.r_[0., off], main, np.r_[off, 0.]]), x)
    np.testing.assert_allclose(cx@inverse_x, x, rtol=0., atol=1.e-10)
    # One loop error per corner and report, with both incident orientations.
    corners = np.nonzero(b)[1].reshape(len(b), 2)[e]
    at = t[:, None]*b.shape[1]+corners
    _, source = np.unique(at.ravel(), return_inverse=True)
    coef = b[e[:, None], corners].ravel()
    l = csr_matrix((coef, (np.repeat(np.arange(len(e)), 2), source.ravel())))
    cy = (3*balance.ALPHA)*(l@l.T)
    return e, x, y, cx, cy, cy@inverse_x


def coefficients(rows, b, use):
    """With v = rate/(1+rate), the score is quadratic and the variance quartic."""
    edge, x, y, cx, cy, d = instruments(rows, b, use)

    def centre(a):
        return a-(np.bincount(edge, weights=a)/np.maximum(1, np.bincount(edge)))[edge]

    w = np.stack([centre(y), centre(d-y)])
    m = w@np.stack([x, -x-y]).T
    score = np.array([m[0, 0], m[0, 1]+m[1, 0], m[1, 1]])

    def gram(cov):
        a = w@(cov@w.T)
        return np.array([a[0, 0], a[0, 1]+a[1, 0], a[1, 1]])

    variance = np.convolve(gram(cx), [1., -2., 1.])
    variance[2:] += gram(cy)
    return score, variance


def invert(score, variance):
    """Drop a cell only if its whole chord exceeds the interpolation error."""
    coeff = np.convolve(score, score)-Z**2*variance
    k = np.arange(5)
    limit = (k*(k-1))@abs(coeff)
    count = 65536
    v = np.linspace(0., 1., count+1)
    gap = poly.polyval(v, coeff)
    guard = limit/(8*count**2)+1.e-10*np.sum(abs(coeff))
    keep = np.minimum(gap[1:], gap[:-1]) <= guard
    return gain.bands(v, keep)


def estimate(rows, b):
    out = {}
    for group, use in gain.groups(rows).items():
        score, variance = coefficients(rows, b, use)
        if variance[0] <= 0:
            raise ValueError('unresolved stopping test')
        out[group] = dict(n=int(use.sum()), stop_z=float(score[0]/np.sqrt(variance[0])),
                          rate=invert(score, variance),
                          score=score.tolist(), variance=variance.tolist())
    return out
