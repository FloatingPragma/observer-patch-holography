"""Number contrasts after a neutral impulse on the uniform sector."""

from dataclasses import dataclass
from math import exp, sqrt

import numpy as np
from scipy.fft import dct

from .reader import Record, Sweep


@dataclass(frozen=True)
class Link:
    bound: float
    grid: np.ndarray
    even: np.ndarray
    odd: np.ndarray

    def moments(self, mass, delays):
        """Return the two spin blocks of I, -iX and -iZ and their derivatives."""
        delays = np.atleast_1d(delays)
        lo = mass**2 - self.bound/8
        if lo <= 0 or not np.isfinite(delays).all():
            raise ValueError("Unsupported spectrum or exposure")
        growth = float(np.max(abs(delays)))*3*self.bound/(16*sqrt(lo))
        if growth > 80:
            raise ValueError("Exposure outside the interpolation range")
        if 800*exp(growth)*2.**(-len(self.grid)) > 1e-13:
            raise ValueError("Increase sample count")
        e = np.sqrt(mass**2 + self.grid)
        phases = delays[:, None]*e
        u, v = np.cos(phases), np.sin(phases)
        a = u @ self.even
        b = (mass*v/e) @ self.even
        c = (v/e) @ self.odd
        da = (-e*v) @ self.even
        dc = u @ self.odd
        return (a, b, c), (da, mass*a, dc)

    def counts(self, mass, delays):
        """Spin-averaged flip, Y contrast and total. Slopes are for time inversion only."""
        (a, b, c), (da, db, dc) = self.moments(mass, delays)

        def inner(u, v):
            return np.sum(u.conj()*v, axis=1).real/2

        flip = inner(b, b)
        change = 2*inner(b, db)
        data = np.column_stack((flip, 2*inner(a, b), flip+inner(a, a)+inner(c, c)))
        slope = np.column_stack((change, 2*(inner(da, b)+inner(a, db)),
                                 change+2*(inner(a, da)+inner(c, dc))))
        return data, slope

    def sweep(self, mass, delay, tick, *, sender=False, order=15):
        if not 0 < tick or delay <= (2*order-1)*tick:
            raise ValueError("Each preparation must precede its detection")
        offsets = tick*np.arange(1, 2*order, 2)*(-1 if sender else 1)
        data, _ = self.counts(mass, delay + np.r_[0., -offsets, offsets])
        return Sweep(Record(*map(float, data[0])), tuple(data[1:1+order, 0].tolist()),
                     tuple(data[1+order:, 0].tolist()))


def links(t, bound, source, receivers, samples=144):
    """Compress only the named spin columns. No eigendecomposition of the sphere."""
    n = t.shape[0]//2
    if not (0 < bound <= 100 and 0 <= source < n and samples >= 16
            and receivers and all(0 <= y < n for y in receivers)):
        raise ValueError("Invalid appointment or transport bound")
    start = np.zeros((2*n, 2), complex)
    start[2*source:2*source+2] = np.eye(2)
    ix = np.array([2*y+s for y in receivers for s in (0, 1)])
    moments = np.empty((len(receivers), 2, samples, 4), complex)
    prev, current = None, start
    for j in range(samples):
        odd = t @ current
        moments[:, 0, j, :] = current[ix].reshape(-1, 4)
        moments[:, 1, j, :] = odd[ix].reshape(-1, 4)
        if j+1 < samples:
            z = (2/bound)*(t @ odd)-current
            prev, current = current, z if j == 0 else 2*z-prev
    grid = (bound/2)*(1+np.cos(np.pi*(np.arange(samples)+.5)/samples))
    weights = dct(moments, type=3, axis=2)/samples
    return {y: Link(bound, grid, *w) for y, w in zip(receivers, weights, strict=True)}
