"""Infer single costs without the generator, its prices or a pair-splitting convention."""

from dataclasses import dataclass

import numpy as np

from ......reader import Band
from ..phase import SHORT_RADIUS, direct, fit
from .design import SIGNED, design, monomials


POWER = 20


@dataclass(frozen=True)
class Costs:
    coefficients: np.ndarray
    uncertainty: np.ndarray

    def predict(self, words):
        if (words.ndim != 2 or words.shape[1] != 20 or not np.isin(words, (0, 1)).all()):
            raise ValueError("Expected twenty change bits")
        row = monomials(words)
        mid = row @ self.coefficients
        err = row @ self.uncertainty
        return [Band(float(x-e), float(x+e)) for x, e in zip(mid, err, strict=True)]


def bookings():
    """The loop is needed only for a nonzero reference residue."""
    return tuple((j, turn) for j, q in enumerate(design().before @ SIGNED)
                 for turn in ((0, 1) if q else (0,)))


def solve(bands):
    d = design()
    if set(bands) != set(bookings()):
        raise ValueError("Need every comparison, including the two charge changes")
    observed = []
    for j, q in enumerate(d.before @ SIGNED):
        first = bands[j, 0]
        if q:
            # Price shares at A are in the ratio 1 to 3, independent of price.
            first = (first.scale(3)-bands[j, 1]).scale(.5)
        observed.append(first)
    low, high = np.array([tuple(b) for b in observed]).T
    if (not np.all(np.isfinite([low, high])) or np.any(low > high)
            or max(abs(low).max(), abs(high).max()) > 10):
        raise ValueError("Invalid phase bounds")
    centre = d.numerator @ ((low+high)/2)/d.denominator
    error = abs(d.numerator) @ ((high-low)/2)/d.denominator+1e-11
    return Costs(centre, error)


def read(trains):
    observations = {}
    for key, train in trains.items():
        if len(train.sine) != POWER+1:
            raise ValueError("Incomplete appointment sequence")
        observations[key] = fit(train)
    return solve(observations)


def unfiltered(sines, subdivisions):
    """The short exposure is one subdivision. The norm bound per shift is .008."""
    if type(subdivisions) is not int or subdivisions < 1:
        raise ValueError("Invalid clock subdivision")
    return solve({key: direct(data, .008, SHORT_RADIUS).scale(subdivisions)
                  for key, data in sines.items()})
