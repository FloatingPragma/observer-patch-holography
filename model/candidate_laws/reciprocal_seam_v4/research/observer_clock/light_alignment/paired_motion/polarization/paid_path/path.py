"""One local work reserve per cut. No orientation labels on occupied charges."""

from collections import Counter
from itertools import combinations
from operator import index

import numpy as np
from scipy.linalg import expm

from ......work import rule
from .. import supply


def cuts(size, number):
    """The cut after i sites sees between lo and hi lowers on its right."""
    if not 0 <= number <= size:
        raise ValueError("Check path inventory")
    for i in range(size+1):
        lo, hi = max(0, number-i), min(number, size-i)
        origin = 3*(lo+hi)//2
        yield origin, (3*hi-origin)**2


def record(size, seats):
    if tuple(sorted(set(seats))) != seats or any(i < 0 or i >= size for i in seats):
        raise ValueError("Expected distinct seats in path order")
    profile = list(cuts(size, len(seats)))
    remaining = len(seats)
    fields = []
    reserves = []
    for i in range(size-1):
        remaining -= i in seats
        origin, total = profile[i+1]
        flux = 3*remaining-origin
        fields.append(flux)
        reserves.append(total-flux*flux)
    return tuple(fields), tuple(reserves)


class Line:
    """Full occupation sector for a small registered path with optional reserve limits."""

    def __init__(self, size, number, limits=None):
        if size < 2:
            raise ValueError("A path needs at least one contact")
        self.size = size
        self.number = number
        self.profile = list(cuts(size, number))
        self.total = (tuple(x[1] for x in self.profile[1:-1]) if limits is None
                      else tuple(map(index, limits)))
        if len(self.total) != size-1 or min(self.total) < 0:
            raise ValueError("One nonnegative capacity per link")
        self.records = {}
        for seats in combinations(range(size), number):
            f, _ = record(size, seats)
            levels = tuple(t-x*x for t, x in zip(self.total, f))
            if min(levels) >= 0:
                self.records[seats] = f, levels
        if not self.records:
            raise ValueError("The chosen bank cannot fund any preparation")
        self.words = tuple(self.records)
        self.index = {w: i for i, w in enumerate(self.words)}
        self.flags = np.array([[j in w for j in range(size)] for w in self.words], int)
        self.perm = [self.exchange(i) for i in range(size-1)]

    def exchange(self, edge):
        order = []
        for seats, (fields, levels) in self.records.items():
            i, j = edge, edge+1
            out = rule.exchange(5*int(i in seats), 5*int(j in seats), fields[i], levels[i])
            dest = set(seats)-{i, j}
            if out.term.left:
                dest.add(i)
            if out.term.right:
                dest.add(j)
            word = tuple(sorted(dest))
            f, b = list(fields), list(levels)
            f[edge], b[edge] = out.term.flux, out.reserve
            if (tuple(f), tuple(b)) != self.records[word]:
                raise ValueError("A field or store history distinguishes the destinations")
            order.append(self.index[word])
        p = np.eye(len(order))[:, order]
        if not np.array_equal(p, p.T):
            raise ValueError("Check the reverse payment")
        return p

    def phase(self, angles):
        return np.diag(np.exp(1j*(self.flags @ angles)))

    def visit(self, edge, paid=True):
        """Remove only the common bank phase. The unpaid branch retains every field."""
        s = self.perm[edge]
        h = rule.RATE*(np.eye(len(s))-s)
        if not paid:
            h += np.diag([sum(x*x for x in f)/rule.PHASE_DENOMINATOR
                          for f, _ in self.records.values()])
        return expm(-1j*h)

    def rotate(self, edge, angle, *, longer=False, paid=True):
        """A fixed contact schedule and scalar voltages. All inputs see the same command."""
        u = self.visit(edge, paid)
        left = self.flags[:, edge]
        right = self.flags[:, edge+1]
        theta = angle-np.pi/2 if longer else angle
        voltage = np.diag(np.exp(1j*theta*(right-left)))
        start = np.diag(np.exp(1j*np.pi*right)) if longer else np.eye(len(u))
        return u @ voltage @ np.linalg.matrix_power(u, 5 if longer else 3) @ start


def terminal(size, seats, winding, stores=0, credit=9):
    """Move the entire sharp word to the paired readout and back. Keep every link."""
    credit = index(credit)
    if credit < max(9, abs(6*winding-9)):
        raise ValueError("Check that the wires can deliver every word")
    rails, remainder = divmod(size-stores, 2)
    if remainder or rails < 1 or stores < 0:
        raise ValueError("Two rails and optional equal-price stores")
    shape = list(cuts(size, len(seats)))
    f, b = record(size, seats)
    links = {(i, i+1): x for i, x in enumerate(f)}
    stock = {i: 5 for i in seats}
    paths, tips = [], []
    count = size
    for i in range(size):
        first = shape[i+1][0]-shape[i][0]
        last = -1 if i < rails else (-2 if i < 2*rails else 0)
        values = list(supply.line(first, last))
        if i < 2*rails:
            values.append(-winding if i < rails else winding-3)
        path = [i, *range(count, count+len(values))]
        count += len(values)
        edges = list(zip(path, path[1:]))
        links.update(zip(edges, values, strict=True))
        paths.append(edges)
        tips.append(path[-1])
    for i in range(rails):
        a, c = tips[i], tips[i+rails]
        links[a-1, c-1] = winding-1
        links[a, c] = 2-winding
    field = supply.wires.ElectricField(links, initial=links)
    for i, current in field.divergence().items():
        needed = int(supply.CHARGE_THIRDS[stock.get(i, 0)]-current)
        if i < size and needed:
            raise ValueError("The reserved path has the wrong exterior")
        for label in supply.frozen(needed):
            links[i, count] = needed
            stock[count] = label
            needed += supply.CHARGE_THIRDS[label]
            i, count = count, count+1
        if needed:
            raise ValueError("Unbalanced frozen branch")
    degree = Counter(j for edge in links for j in edge)
    if max(degree.values()) > 3:
        raise ValueError("Fourth gateway")
    field = supply.wires.ElectricField(links, initial=links)
    initial = stock.copy()
    active = [edge for path in paths for edge in path]
    balances = dict.fromkeys(active, credit)
    funding = sum(balances.values())
    baseline = sum(x*x for x in links.values())+sum(b)+funding
    payments = []

    def check():
        for i, current in field.divergence().items():
            if current != supply.CHARGE_THIRDS[stock.get(i, 0)]:
                raise ValueError("Stock and field disagree")

    def move(i, j):
        key = (i, j) if (i, j) in balances else (j, i)
        flux = field.read(i, j)
        if int(flux) != flux:
            raise ValueError("Nonintegral field on a delivery wire")
        out = rule.exchange(stock.get(i, 0), stock.get(j, 0), int(flux), balances[key])
        if not out.admitted:
            raise ValueError("Wire exhausted its payment")
        balances[key] = out.reserve
        outcome = out.term
        if i not in stock and j not in stock:
            if outcome.flux != field.read(i, j) or outcome.left or outcome.right:
                raise ValueError("A vacant wire wrote a charge")
            return
        if (outcome.left, outcome.right) != (0, 5):
            raise ValueError("Expected a vacant destination")
        stock[j] = stock.pop(i)
        field.apply_term(i, j, outcome)
        if field.read(j, i) != -outcome.flux:
            raise ValueError("Missing opposite reading")
        payments.append(int(outcome.flux**2-outcome.prior_flux**2))

    check()
    # Visit every wire. Empty wires see the same command and remain empty.
    for i, j in active:
        move(i, j)
    check()
    if tuple(i for i, x in enumerate(tips) if x in stock) != seats:
        raise ValueError("Charge delivered to wrong detector")
    paid = sum(payments)
    if paid != sum(field.read(*k)**2-x*x for k, x in links.items()):
        raise ValueError("The terminal account missed a change")
    # Turn off the delivery reserves while waiting. The voltage switches
    # exchange opposite amounts of work on the two sides of the wait.
    switch = -sum(balances.values())
    if paid != funding+switch:
        raise ValueError("Field and independent work stores disagree")
    for i, j in reversed(active):
        move(j, i)
    check()
    if any(value != credit for value in balances.values()):
        raise ValueError("Incomplete repayment")
    if sum(payments) or stock != initial or any(field.read(*k) != x for k, x in links.items()):
        raise ValueError("A route remained open")
    return dict(baseline=baseline, work=paid, activity=sum(abs(x) for x in payments),
                links=len(links), transfers=len(payments), funding=funding,
                switches=(switch, -switch), unswitched=paid-funding-switch)
