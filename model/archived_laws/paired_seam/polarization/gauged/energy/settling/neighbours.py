"""Infer a source from the records of its three neighbours, without its own clock."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from .....conversion import reciprocal, times
from .....reader import Band
from ...timing.reader import ratio


# The columns are independent commanded reversals. These are preparation labels.
MASKS = ((np.arange(1024)[:, None] >> np.arange(10)) & 1).astype(float)


@dataclass(frozen=True)
class Calibration:
    base: np.ndarray       # receiver, mode
    reverse: np.ndarray    # reverse all the other occupations on that star
    single: np.ndarray     # receiver, mode, single source setting
    error: float           # absolute angular error of each entry and test reading

    def __post_init__(self):
        if (self.base.shape != (3, 10) or self.reverse.shape != (3, 10)
                or self.single.shape != (3, 10, 10) or not 0 <= self.error < 1
                or not all(np.isfinite(v).all() for v in (self.base, self.reverse, self.single))):
            raise ValueError("Incomplete comparison on three stars")

    def codes(self):
        matrix = (self.base[:, :, None]-self.single).reshape(30, 10)
        return MASKS @ matrix.T

    def padding(self):
        return 2e-12*float(abs(self.base).max())

    def separation(self):
        """Least distance between distinct predicted changes in any single reading."""
        table = self.codes()
        distances = cKDTree(table).query(table, k=2, p=np.inf)[0]
        return float(distances[:, 1].min())

    def compatible(self, test):
        """Retain a superset of the compatible sources, given separate error bounds."""
        if test.shape != self.base.shape or not np.isfinite(test).all():
            raise ValueError("Incomplete observation")
        residual = self.codes()-(self.base-test).ravel()
        error = 2*np.maximum(1, MASKS.sum(axis=1))*self.error+self.padding()
        return np.flatnonzero(abs(residual).max(axis=1) <= error)

    def energy(self, test):
        """Use only the calibration and test records. Unit is the first receiver's tick."""
        candidates = self.compatible(test)
        if len(candidates) != 1:
            return candidates, None
        return candidates, self.scale().identified(int(candidates[0]), test)

    def scale(self):
        return Scale(self.base, self.reverse, self.single[0, :, 0], self.error)


def product(a, b):
    """Signed interval product."""
    ends = [x*y for x in a for y in b]
    return Band(min(ends), max(ends))


class Scale:
    """One reference reversal at the source. Keep no library of source signatures."""

    def __init__(self, base, reverse, reference, error):
        if (base.shape != (3, 10) or reverse.shape != base.shape or reference.shape != (10,)
                or not 0 <= error < 1
                or not all(np.isfinite(v).all() for v in (base, reverse, reference))):
            raise ValueError("Incomplete scale calibration")
        self.base = base
        self.error = error
        self.bare = []
        for row in (base+reverse)/2:
            self.bare.append([Band(t-error, t+error) for t in row])
        if any(b.low <= 0 for row in self.bare for b in row):
            raise ValueError("Unresolved bare frequency")
        self.units = [Band(1., 1.)] + [
            ratio(self.bare[0][0], v[0]) for v in self.bare[1:]]
        self.total = sum(self.bare[0], Band(0., 0.)).scale(.5)
        # Distinct components remove the local exchange correction.
        change = base[0, 2]-reference[2]
        price = Band(change-2*error, change+2*error)
        self.strength = ratio(price.scale(3), times(self.bare[0][0], self.bare[0][2]))
        self.factor = times(self.bare[0][0], reciprocal(self.projection(reference)))

    def projection(self, row):
        total = Band(0., 0.)
        for b, d in zip(self.bare[0], self.base[0]-row, strict=True):
            total += product(b, Band(d-2*self.error, d+2*self.error))
        return total

    def weigh(self, test):
        """The spin sums suffice. No classification of the unknown is needed."""
        if test.shape != self.base.shape or not np.isfinite(test).all():
            raise ValueError("Incomplete observation")
        return self.work(product(self.factor, self.projection(test[0])), test)

    def identified(self, mask, test):
        """Apply after unique decoding. Column membership is public after that step."""
        if mask not in range(len(MASKS)):
            raise ValueError("Unknown source")
        r = sum((self.bare[0][j] for j in np.flatnonzero(MASKS[mask])), Band(0., 0.))
        return self.work(r, test)

    def work(self, r, test):
        # R, S and all shifts are in the first neighbour's tick units.
        # R*(1+c*S)-c*R^2/2 + half the summed response.
        other = self.total-r.scale(.5)
        energy = r+product(product(self.strength, r), other)
        for row, factor in zip(self.base-test, self.units, strict=True):
            centre = float(row.sum())
            radius = 20*self.error+1e-13*abs(centre)
            energy += product(factor, Band(centre-radius, centre+radius)).scale(.5)
        return energy
