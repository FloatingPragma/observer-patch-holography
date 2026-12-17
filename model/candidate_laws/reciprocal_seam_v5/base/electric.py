"""Loads and charges of the seven stocks, and the signed change that an exchange writes on its link."""

from dataclasses import dataclass
from fractions import Fraction

# Stock labels: vacancy, three colours, two weak ports and the double.
LOADS = (0, 1, 1, 1, 1, 1, 2)
# Each integer is one third of the independently calibrated electric unit.
CHARGE_THIRDS = (0, 1, 1, 1, 0, -3, -3)


@dataclass(frozen=True)
class LinkTerm:
    left: int
    right: int
    flux: int | Fraction
    amplitude: object
    collar: tuple[int, int] | None
    prior_flux: int | Fraction


def flux_after(left, right, next_left, next_right, flux=0):
    """Outward flux at the left endpoint after a charge-conserving comparison."""
    left_change = CHARGE_THIRDS[next_left] - CHARGE_THIRDS[left]
    right_change = CHARGE_THIRDS[next_right] - CHARGE_THIRDS[right]
    if left_change + right_change:
        raise ValueError("A local seam comparison must conserve total electric charge")
    return flux + left_change


def swap_term(left, right, flux=0):
    """Apply a booked full exchange of the material labels and their charge current."""
    return LinkTerm(right, left, flux_after(left, right, right, left, flux), 1, None, flux)
