"""One irreversible comparison, using only the reports at a three-contact star."""

from dataclasses import dataclass

import numpy as np

from ....law import Law
from ..law import Repair
from .words import BALANCED, BOND, FULL, HAND, MAX_WORD, SQUARE, exchange_cost


@dataclass(frozen=True)
class Report:
    counter: int
    word: int

    def __post_init__(self):
        if self.counter not in range(-3, 4) or self.word not in range(MAX_WORD+1):
            raise ValueError("Invalid local reading")

    @property
    def hand(self):
        return int(HAND[self.word])


QUIET = Report(0, BALANCED)


def seed(sign, component=0):
    """Align the two X orbitals of just one component at zero counter."""
    if sign not in (-1, 1) or component not in range(5):
        raise ValueError("Choose one sign and component")
    return Report(0, BALANCED ^ (1 << (2*component+int(sign == 1))))


def polar(sign, magnitude):
    if sign not in (-1, 1) or magnitude not in range(1, 4):
        raise ValueError("Invalid polarized report")
    return Report(sign*magnitude, MAX_WORD if sign > 0 else 0)


def quadratic(hand, neighbours, coupling):
    """The variable part is a q^2 - b q plus the projected hop correction."""
    a = Law().cost+3*BOND-coupling*(hand**2-SQUARE)/2
    b = hand+sum((2*BOND+coupling*hand*y.hand/3)*y.counter for y in neighbours)
    return a, b


def compare(here, neighbours, weight, repair=Repair()):
    """Strictly downhill open write after a local sign is resolved."""
    if len(neighbours) != 3:
        raise ValueError("Need three reciprocal contacts")
    coupling = repair.coupling
    old_a, old_b = quadratic(here.hand, neighbours, coupling)
    if old_b == 0:
        return here, 0.
    sign = 1 if old_b > 0 else -1
    a, b = quadratic(sign*FULL, neighbours, coupling)
    costs = [a*r*r-sign*b*r for r in (1, 2, 3)]
    choice = 1+costs.index(min(costs))
    out = polar(sign, choice)
    if out == here:
        return here, 0.
    gain = (old_a*here.counter-old_b)*here.counter-costs[choice-1]
    if here.word != out.word and coupling:
        other = np.array([y.word for y in neighbours])
        change = (exchange_cost(here.word, other, weight)
                  - exchange_cost(out.word, other, weight))
        gain += (2*coupling/3)*float(change.sum())
    if gain <= 1e-10:
        return here, 0.
    return out, gain


def table(repair):
    """Exhaust the reachable neighbour sums, with no supplied final magnitude."""
    rows = []
    for total in range(10):
        neighbours = [polar(1, min(3, total-3*k)) if total > 3*k else QUIET for k in range(3)]
        a, b = quadratic(FULL, neighbours, repair.coupling)
        costs = [a*q*q-b*q for q in range(4)]
        best, next_best = sorted(range(4), key=costs.__getitem__)[:2]
        rows.append((best, costs[best], costs[next_best]-costs[best]))
    return rows
