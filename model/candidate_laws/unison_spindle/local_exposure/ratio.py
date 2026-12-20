"""An unknown conversion shared by two exposures at one station."""

import numpy as np
from scipy.special import logsumexp, ndtr

POWERS = (-1, 0, .5, 1, 1.5, 2)
SCALES = np.array([.25, 1., 3.])
STAKES = np.array([1/16, 1/8, 1/4, 1/2, 3/4])
LIMIT = np.log(10000.)
PAD = 1.e-8
AXES = ('contact', 'bisector', 'fixed')


def directions(select, axis):
    """Choose one axis for the pair. Only a joint sign reversal can differ."""
    if axis == 'contact':
        column = np.argmax(abs(select[:, 0]*select[:, 1]), axis=1)
        return np.eye(3)[column]
    if axis == 'fixed':
        return np.tile(np.eye(3)[0], (len(select), 1))
    if axis != 'bisector':
        raise ValueError('unknown detector')
    lengths = np.linalg.norm(select, axis=2)
    u = select/np.where(lengths > 0, lengths, 1.)[:, :, None]
    flip = np.where((u[:, 0]*u[:, 1]).sum(1) < 0, -1., 1.)
    q = u[:, 0]+flip[:, None]*u[:, 1]
    q[lengths.min(1) == 0] = np.eye(3)[0]
    return q/np.linalg.norm(q, axis=1)[:, None]


def project(raw, covariance, lengths, swap, axis):
    """Normalize held electric and loop readings by their own noise.

    raw indexes station, interval, instrument and contact. Opening and
    closing readings never enter selection and scoring in the same role.
    """
    select, score = (1, 0) if swap else (0, 1)
    choose = raw[:, :, select]
    q = directions(choose, axis)
    orient = np.where((choose*q[:, None]).sum(2) < 0, -1., 1.)
    x = (raw[:, :, score]*q[:, None]).sum(2)*orient/np.sqrt(6.)
    variance = np.einsum('ij,ijk,ik->i', q, covariance, q)[:, None]/lengths
    if not (np.isfinite(variance).all() and (variance > 0).all()):
        raise ValueError('degenerate force direction')
    y = (raw[:, :, 2]*q[:, None]).sum(2)*orient/np.sqrt(variance)
    if not (np.isfinite(raw).all() and np.isfinite(y).all() and len(x)):
        raise ValueError('missing or nonfinite readings')
    return x, y


def mixture(z):
    """Log of the arithmetic mean of the thirty products."""
    totals = np.log1p(z[:, :, :, None]*STAKES).sum(0)
    return float(logsumexp(totals)-np.log(totals.size))


class Ratio:
    """Compare the first interval with the second, keeping the noise of each."""

    def __init__(self, x, y, lengths):
        if len(x) == 0 or x.shape != y.shape or x.shape[1:] != (2,):
            raise ValueError('missing pairs')
        self.scale = np.sqrt(lengths[0]/lengths[1])
        self.a = x[:, 0]*y[:, 1]
        self.b = x[:, 1]*y[:, 0]
        self.u = x[:, 0]**2
        self.v = x[:, 1]**2

    def _sd(self, first, second):
        # The added noise on the second force multiplies the first impulse.
        extra = self.u*(1-second**2)+self.v*(1-first**2)
        return np.sqrt(extra[:, None]+SCALES**2)

    def test(self, ratio):
        """One specified ratio of impulse response per unit mean force."""
        if ratio < 0 or not np.isfinite(ratio):
            raise ValueError('expected a finite nonnegative ratio')
        t = ratio/self.scale
        first, second = min(1., t), 1/max(1., t)
        d = self.a*second-self.b*first
        z = 2*ndtr(d[:, None]/self._sd(first, second))-1
        value = mixture(np.stack([z, -z], axis=2))
        return dict(log_e=value, reject=bool(value > LIMIT+PAD),
                    positive=int((d > 0).sum()), ties=int((d == 0).sum()))

    def bounds(self, a, b, reciprocal):
        """Enclose all scores as one normalized noise scale runs from a to b."""
        if not 0 <= a <= b <= 1:
            raise ValueError('scale outside the unit interval')
        if reciprocal:
            left, right = self.a*a-self.b, self.a*b-self.b
            small, large = self._sd(1., b), self._sd(1., a)
        else:
            left, right = self.a-self.b*a, self.a-self.b*b
            small, large = self._sd(b, 1.), self._sd(a, 1.)
        lo = np.minimum(left, right)[:, None]
        hi = np.maximum(left, right)[:, None]
        low = 2*ndtr(lo/np.where(lo < 0, small, large))-1
        high = 2*ndtr(hi/np.where(hi > 0, small, large))-1
        return (mixture(np.stack([low, -high], axis=2)),
                mixture(np.stack([high, -low], axis=2)))

    def cover(self):
        """Both halves of the nonnegative axis, including the limiting tail."""
        keep = []

        def split(a, b, reciprocal):
            low, high = self.bounds(a, b, reciprocal)
            if low > LIMIT+PAD:
                return
            if high <= LIMIT or b-a <= 1/4096:
                keep.append((1/b, 1/a if a else np.inf) if reciprocal else (a, b))
                return
            mid = (a+b)/2
            split(a, mid, reciprocal)
            split(mid, b, reciprocal)

        for reciprocal in (False, True):
            split(0., 1., reciprocal)
        union = []
        for a, b in sorted(keep):
            if union and a == union[-1][1]:
                union[-1][1] = b
            else:
                union.append([a, b])
        return [[float(a*self.scale), float(b*self.scale) if b < np.inf else None]
                for a, b in union]


def comparisons(raw, covariance, lengths):
    results = {}
    equal = lengths[0] == lengths[1]
    for swap in (False, True):
        for axis in AXES:
            if equal and axis == 'fixed':
                continue
            x, y = project(raw, covariance, lengths, swap, axis)
            model = Ratio(x, y, lengths)
            name = axis + ('-open' if swap else '-close')
            tests = results[name] = {}
            if axis != 'fixed':
                for p in (0,) if equal else POWERS:
                    tests[str(p)] = model.test((lengths[0]/lengths[1])**p)
            if not equal:
                tests['cover'] = model.cover()
    return results
