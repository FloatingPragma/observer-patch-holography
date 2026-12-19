"""Bound the mean pulse shift without fitting or dividing by a gain."""
import numpy as np
from scipy.linalg import block_diag
from scipy.special import logsumexp

from . import waveform

RISK = .001/4
FRACTIONS = np.arange(1, 16)/16


def measurements(series):
    """Use one covariance block per station, with any repeated readings shared."""
    values, weights, covariance = [], [], []
    for span, groups in series.values():
        for sign, (x, v, _, _, _, valid, cross) in zip((1, -1), groups, strict=True):
            if not valid:
                raise ValueError('missing gain contrasts')
            values.extend(x)
            weights.extend((sign/span, -sign/span))
            covariance.append(np.block([[v[0], cross], [cross.T, v[1]]]))
    return np.array(values), np.array(weights)/len(series), block_diag(*covariance)


def quadratic(weights):
    """Linear and quadratic terms of the lower bound in (gain minus one, moment)."""
    linear = np.column_stack([np.zeros_like(weights), weights]).ravel()
    matrix = block_diag(*(np.array([[waveform.LIMIT*abs(w), w/2], [w/2, 0.]])
                          for w in weights))
    return linear, matrix


def scores(readings, weights, covariance):
    """The expectation of each exponential is exp(scale * bound at the true means)."""
    z = (readings-[1., 0.]).ravel()
    linear, matrix = quadratic(weights)
    root = np.linalg.cholesky(covariance)
    eigen, axes = np.linalg.eigh(root.T@matrix@root)
    scales = FRACTIONS/(2*eigen[-1])
    d = 1.-2*scales[:, None]*eigen
    if not np.all(d > 0):
        raise ArithmeticError('singular Gaussian correction')
    gradient = axes.T@root.T@(linear-2*matrix@z)
    observed = linear@z-z@matrix@z
    correction = (np.log(d)+np.square(scales[:, None]*gradient)/d).sum(axis=1)/2
    return scales, scales*observed-correction


def lower(readings, weights, covariance):
    scales, logs = scores(readings, weights, covariance)
    lo, hi = -waveform.LIMIT*abs(weights).sum(), waveform.LIMIT*abs(weights).sum()
    for _ in range(48):
        trial = (lo+hi)/2
        if logsumexp(logs-scales*trial) > np.log(len(logs)/RISK)+1.e-8:
            lo = trial
        else:
            hi = trial
    return float(lo)


def interval(series):
    if not series:
        raise ValueError('no repeat measurements')
    if not all(row[5] for _, groups in series.values() for row in groups):
        extent = np.mean([4*waveform.LIMIT/span for span, _ in series.values()])
        return [-float(extent), float(extent)]
    x, w, v = measurements(series)
    return [lower(x, w, v), -lower(x, -w, v)]
