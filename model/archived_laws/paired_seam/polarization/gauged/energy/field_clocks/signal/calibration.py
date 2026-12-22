"""Infer a complete field generator in ticks from local neutral phases."""

from dataclasses import dataclass

import numpy as np

from ......reader import Band
from ....timing.reader import overlap, ratio
from ....law import prices
from ...settling.neighbours import product
from ...settling.words import STRENGTH
from ..apparatus import hands
from ..reader import ZERO
from .operator import ORDER, generator


def emission(net, final, repair, patch, end, tick, *, magnetic=1.):
    """Compare the neutral hand in the presence of held loop settings."""
    face = patch.rings[end]
    x = patch.book(end)
    zero = np.zeros(len(final))
    data = hands(net, final, repair, face, zero, (tick,)*len(face), settled=True)
    records = {k: data[x, 8, k, -1, -1] for k in ("base", "mate", "stars")}
    # All variable shares on this face have the same expectation.
    w = 1+sum(y in face for y in net.neighbours[x])/3
    r = abs(final[x].counter)
    multiplier = 2*repair.coupling*tick*STRENGTH[8]*r*w
    for j in range(1, ORDER):
        records[j] = records["base"]-multiplier*prices()[j]
    for sign, key in ((1, "plus"), (-1, "minus")):
        half = (prices()[1]-sign*magnetic/len(face))/2
        records[key] = records["base"]-multiplier*half
    return records


def centre(x):
    return sum(x)/2


def radius(x):
    return (x.high-x.low)/2


@dataclass(frozen=True)
class Calibration:
    price: tuple
    magnetic: Band
    interaction: Band
    hand: Band

    def operator(self, patch):
        return generator(patch, np.array(list(map(centre, self.price))),
                         centre(self.magnetic), centre(self.interaction))

    def error(self, patch):
        """Operator norm error per tick from summing all affected shares."""
        single = max(map(radius, self.price))
        biggest = max(max(map(abs, p)) for p in self.price)
        error = 1.5*single+.6*radius(self.magnetic)
        bound = 1.5*biggest+.6*max(map(abs, self.magnetic))
        return len(patch.neighbours)*(error+radius(self.interaction)*bound**2
                                      +2*self.interaction.high*error*bound)


def infer(records, length):
    """The observer knows the loop length and the public orientation of each test."""
    if (length not in (5, 6)
            or set(records) != {"base", "mate", "stars", "plus", "minus", *range(1, ORDER)}):
        raise ValueError("Incomplete neutral phase settings")
    d = records["base"]
    same = d-records["mate"]
    hand = d+same.scale(1.5)-(d-records["stars"]).scale(.5)
    if min(hand.low, same.low) <= 0:
        raise ValueError("No resolved matter calibration")
    factor = ratio(hand, same).scale(3/5)
    price = [ZERO]+[product(factor, d-records[j]) for j in range(1, ORDER)]
    for j in range(1, ORDER):
        price[j] = overlap(price[j], price[-j])
    if any(v.low <= 0 for v in price[1:]):
        raise ValueError("The first label is not a resolved price minimum")
    magnetic = product(factor, records["plus"]-records["minus"]).scale(length)
    interaction = ratio(same, product(hand, hand))
    return Calibration(tuple(price), magnetic, interaction, hand)
