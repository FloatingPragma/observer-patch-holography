"""Conditional phase conversion for a clock declaring one Planck time per record.

The SI definitions fix h, e and c. The Planck time uses nominal CODATA 2022.
This convention assigns units to phases, never an energy zero or species.
"""

from math import isfinite, pi

PLANCK_TIME = 5.391247e-44
TIME_UNCERTAINTY = 6e-49
HBAR = 6.62607015e-34 / (2 * pi)
ELEMENTARY_CHARGE = 1.602176634e-19
C = 299792458


def ev(phase, counts, *, tick_seconds=PLANCK_TIME):
    """Phase in radians over the named number of continuing observer records."""
    if (
        type(counts) is not int
        or counts < 1
        or not isfinite(tick_seconds)
        or tick_seconds <= 0
    ):
        raise ValueError("Need a positive record count and seconds per record")
    return phase * HBAR / (counts * tick_seconds * ELEMENTARY_CHARGE)


def equivalent_kg(energy_ev):
    return energy_ev * ELEMENTARY_CHARGE / C**2
