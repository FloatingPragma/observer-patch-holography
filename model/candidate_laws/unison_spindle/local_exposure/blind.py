"""Infer a relative exposure from a pair of boundary instruments and mean forces."""

import numpy as np
from scipy.special import logsumexp

from . import ratio

T = np.r_[2.**np.arange(-8, 1), -2.**np.arange(-8, 1)]
U = (np.sqrt(1+4*T*T)-1)/4


def average(values):
    return float(logsumexp(values)-np.log(len(T)))


class Evidence:
    """Store five sums. Neither the length nor the noise of a mean is needed."""

    def __init__(self, x, y):
        if (x.ndim != 2 or x.shape[1] != 2 or not len(x) or x.shape != y.shape
                or not np.isfinite(x).all() or not np.isfinite(y).all()):
            raise ValueError('invalid station pairs')
        self.forward = x[:, 0]@y[:, 1]
        self.reverse = x[:, 1]@y[:, 0]
        self.electric = np.sum(x*x)
        self.force = np.sum(y*y, axis=0)
        self.count = len(x)

    def coefficients(self, reciprocal):
        """One quadratic log product per stake on either side of unity."""
        base = self.count*np.log1p(2*U)-U*self.electric
        if reciprocal:
            return base-T*self.reverse-U*self.force[0], T*self.forward, -U*self.force[1]
        return base+T*self.forward-U*self.force[1], -T*self.reverse, -U*self.force[0]

    def cover(self):
        keep = []

        def split(a, b, reciprocal, coefficients):
            zero, linear, square = coefficients
            left = zero + a*(linear + a*square)
            right = zero + b*(linear + b*square)
            # Concave log products attain their minima at endpoints.
            if average(np.minimum(left, right)) > ratio.LIMIT+ratio.PAD:
                return
            # Bound the largest rise above the chord by the second derivative.
            high = np.maximum(left, right)-square*(b-a)**2/4
            if average(high) <= ratio.LIMIT or b-a <= 1/65536:
                keep.append((1/b, 1/a if a else np.inf) if reciprocal else (a, b))
                return
            mid = (a+b)/2
            split(a, mid, reciprocal, coefficients)
            split(mid, b, reciprocal, coefficients)

        for side in (False, True):
            split(0., 1., side, self.coefficients(side))
        intervals = []
        for a, b in sorted(keep):
            if intervals and a == intervals[-1][1]:
                intervals[-1][1] = b
            else:
                intervals.append([a, b])
        return [[a, b if np.isfinite(b) else None] for a, b in intervals]

    def read(self):
        spans = self.cover()
        if not spans:
            decision = 'empty'
        elif spans[0][0] > 1:
            decision = 'earlier'
        elif spans[-1][1] is not None and spans[-1][1] < 1:
            decision = 'later'
        else:
            decision = 'unresolved'
        return dict(cover=spans, decision=decision, log_equal=average(
            sum(self.coefficients(False))))


def infer(chronological, single_covariance):
    """Use a single-read noise scale on both sides, however long the exposures."""
    if (chronological.ndim != 4 or chronological.shape[1:] != (2, 3, 3)
            or single_covariance.shape != (len(chronological), 3, 3)):
        raise ValueError('two full readings per station required')
    results = {}
    for swap in (False, True):
        for axis in ratio.AXES:
            x, y = ratio.project(chronological, single_covariance, (1, 1), swap, axis)
            label = axis + ('-open' if swap else '-close')
            results[label] = Evidence(x, y).read()
    return results
