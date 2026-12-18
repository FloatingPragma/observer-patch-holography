"""Thresholds visible to a local, charge-neutral interference experiment."""

from dataclasses import dataclass
from math import isfinite, pi

from ...reader import Band
from .law import ORDER


@dataclass(frozen=True)
class Line:
    success_floor: float
    mean: Band
    quarter: float
    amplitude_error: float


def line(masses, charges, signs, kinetic):
    """One local mode from each of several distinct, separately conserved components."""
    if (not len(masses) or len(masses) % 2 or not isfinite(kinetic) or kinetic < 0
            or not all(isfinite(x) and x > 0 for x in masses)
            or not all(s in (-1, 1) for s in signs) or len(signs) != len(masses)
            or sum(p*s for p, s in zip(charges, signs, strict=True)) % ORDER):
        raise ValueError("Need a neutral even pulse in gapped components")
    success = 1 - sum(kinetic/(4*m*m) for m in masses)
    if success <= 0:
        raise ValueError("Success not guaranteed")
    lower = sum(masses)
    excess = sum(kinetic/(2*m) for m in masses)/success
    quarter = pi/(2*lower)
    return Line(success, Band(lower, lower+excess), quarter, quarter*excess)
