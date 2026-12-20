"""Simultaneous lower bounds for the sum of probability angles on a chain."""

import numpy as np
from scipy.special import betaincinv, xlogy

from .order import TOL, angle

RISK = .001


def log_likelihood(k, n, p):
    return float((xlogy(k, p)+xlogy(n-k, 1-p)).sum())


def single(k, n, p, q):
    """Exact one-sided binomial bound in the direction fixed by the design."""
    if p == q:
        return 0.
    if p < q:
        k, q = n-k, 1-q
    if not k:
        return 0.
    lo = betaincinv(k, n-k+1, RISK)
    return max(0., float(angle(lo-TOL)-angle(q+TOL)))


def solution(k, n, origin, penalty):
    """Maximize each concave log likelihood less penalty times angular change."""
    def up(count):
        return np.arctan2(4*count, penalty+np.sqrt(penalty**2+16*count*(n-count)))
    return np.clip(origin, up(k), np.pi/2-up(n-k))


def support(k, n, origin, penalty):
    """Upper bound by the tangent, checked at both endpoints and the kink."""
    theta = np.clip(solution(k, n, origin, penalty), 1.e-10, np.pi/2-1.e-10)
    slope = 2*(k/np.tan(theta)-(n-k)*np.tan(theta))
    offset = np.maximum.reduce([slope*(origin-theta),
                                -slope*theta-penalty*origin,
                                slope*(np.pi/2-theta)-penalty*(np.pi/2-origin)])
    return float((2*k*np.log(np.sin(theta))+2*(n-k)*np.log(np.cos(theta))+offset).sum())


def lower(k, n, prediction, stopped):
    """No common angle per home, sign or report is required."""
    k, prediction, stopped = (np.asarray(x) for x in (k, prediction, stopped))
    if (k.ndim != 1 or k.shape != prediction.shape or k.shape != stopped.shape or n <= 0
            or not np.all((0 <= k) & (k <= n)) or not np.all(k == k.astype(int))
            or not np.all((0 <= prediction) & (prediction <= 1))
            or not np.all((0 <= stopped) & (stopped <= 1))):
        raise ValueError('invalid calibration or counts')
    if not len(k):
        return 0.
    if len(k) == 1:
        return single(int(k[0]), n, prediction[0], stopped[0])

    threshold = log_likelihood(k, n, prediction)+np.log(RISK)
    if log_likelihood(k, n, stopped) >= threshold:
        return 0.
    origin = angle(stopped)
    # Choose the slope by bisection. Every positive slope gives a valid
    # lower bound using the same joint likelihood event.
    left, right = 0., 1.
    def above(penalty):
        return log_likelihood(k, n, np.sin(solution(k, n, origin, penalty))**2) > threshold
    while above(right) and right < 1.e9:
        right *= 2
    for _ in range(56):
        mid = (left+right)/2
        if above(mid):
            left = mid
        else:
            right = mid
    bound = (threshold-support(k, n, origin, right)-1.e-6)/right
    error = np.maximum(origin-angle(stopped-TOL), angle(stopped+TOL)-origin)
    return max(0., float(bound-error.sum()))


def assess(k, n, forecast, stopped):
    evidence = log_likelihood(k, n, forecast)-log_likelihood(k, n, stopped)
    return dict(lower=lower(k, n, forecast, stopped), log_vs_stopped=evidence)
