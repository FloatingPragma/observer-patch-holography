"""Electric charges and compensators for terminal placements."""

from .....turn_pairs import wires
from ...... import dynamics
from .......reciprocal_seam.electric import CHARGE_THIRDS, swap_term


def bill(start):
    term = swap_term(5, 0, start)
    if term.left != 0 or term.right != 5:
        raise ValueError("Check lower delivery")
    return int(term.flux**2-start**2)


def line(a, b):
    return (a, -3-a, -3-b, b)


def frozen(required):
    """Stocks of sum minus the required outward reading at the attachment."""
    lowers = max(0, (required+2)//3)
    return [5]*lowers+[1]*(3*lowers-required)
