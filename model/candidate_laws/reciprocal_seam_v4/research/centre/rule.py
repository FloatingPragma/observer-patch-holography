"""One extra measured price on a contact. Keep the charged link transaction."""

from dataclasses import dataclass
from fractions import Fraction as F

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q, swap_term
from ..work.rule import repair

LOAD = (0, 1, 1, 1, 1, 1, 2)
# Block-scalar central turn exp(2π i Y/6), Y = 2 on colours and −3 on weak singles.
Y = (0, 2, 2, 2, -3, -3, -6)


def price(z):
    return int(z % 2 != 0) + int(z % 3 != 0)


@dataclass(frozen=True, slots=True)
class Contact:
    left: int
    right: int
    f: int
    reserve: int
    z: int
    credit: int

    def __post_init__(self):
        if min(self.reserve, self.credit) < 0 or not 0 <= self.z < 6:
            raise ValueError("Invalid local reading")
        if self.credit and 1 not in (LOAD[self.left], LOAD[self.right]):
            raise ValueError("Only a single can carry the credit")

    def check(self):
        """The incident credit is the sum on singles. No transfer for two singles."""
        left_label, r = self.left, self.right
        return (
            Q[left_label] - self.f,
            Q[r] + self.f,
            (Y[left_label] - self.z) % 6,
            (Y[r] + self.z) % 6,
            self.f**2 + self.reserve,
            LOAD[left_label] ** 2 + LOAD[r] ** 2 + price(self.z) + self.credit,
        )


def full(c):
    """Full conditional exchange. The credit follows the only single."""
    left_label, r = c.left, c.right
    if abs(LOAD[left_label] - LOAD[r]) != 1:
        return c
    f = int(swap_term(left_label, r, c.f).flux)
    reserve = c.reserve + c.f**2 - f * f
    z = (c.z + Y[r] - Y[left_label]) % 6
    credit = c.credit + price(c.z) - price(z)
    if min(reserve, credit) < 0:
        return c
    return Contact(r, left_label, f, reserve, z, credit)


def strict(c):
    """Original charged column with the coin carried by the selected endpoint."""
    if {c.left, c.right} != {0, 6}:
        raise ValueError("Strict opening requires a double and a vacancy")
    arms = repair(c.left, c.right, c.f, c.reserve)
    if not arms[0].admitted:
        return [(c, None, None, F(1))]
    z = (c.z + 3) % 6
    credit = 2 + price(c.z) - price(z)
    out = []
    for arm in arms:
        t = arm.term
        coin, sign = t.collar
        x = Contact(t.left, t.right, int(t.flux), int(arm.reserve), z, credit)
        out.append((x, coin, sign, F(t.amplitude)))
    return out


def share(left, right, a, b):
    """When both loads are one, a remaining one-unit tie in the same block."""
    if LOAD[left] == LOAD[right] == 1 and Y[left] == Y[right] and abs(a - b) == 1:
        return b, a
    return a, b
