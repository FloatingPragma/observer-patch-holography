"""Correct one transmission pair using the recovered corner products."""

from math import prod
import numpy as np
from .byte_reader import P, inv
from .surface_fit import complete


class Checks:
    def __init__(self, mate, rings, square):
        self.mate = mate
        self.rings = rings
        self.square = square
        self.lengths = np.array(list(map(len, rings)))
        self.roots = [g for g in range(1, P) if g * g % P == square]
        self.indices = np.array([list(r) + [len(mate)] * (6 - len(r)) for r in rings])
        self.owner = np.full(len(mate), -1)
        for i, r in enumerate(rings):
            self.owner[list(r)] = i
        self.between = {}
        for d, b in enumerate(mate):
            key = (self.owner[d], self.owner[b])
            if min(key) < 0 or key in self.between or key[0] == key[1]:
                raise ValueError("Non-simple corner graph")
            self.between[key] = d
        if len(self.roots) != 2 or (self.lengths == 5).sum() != 12:
            raise ValueError("Need both roots and twelve pentagons")

    def read(self, received, erased=()):
        """Known erasures or a single unknown bad pair. No promise for mixed faults."""
        a = np.array(received, dtype=np.int64, copy=True)
        if len(erased) > 2:
            raise ValueError("Outside erasure guarantee")
        for d in erased:
            a[[d, self.mate[d]]] = 0
        if np.any((a < 0) | (a >= P)):
            raise ValueError("Invalid byte")
        products = np.prod(np.append(a, 1)[self.indices], axis=1) % P
        votes = products[self.lengths == 5]
        roots = [g for g in self.roots if sum(votes == pow(g, 5, P)) > 6]
        if len(roots) != 1:
            raise ValueError("No majority on the pentagons")
        g = roots[0]
        if erased:
            return complete(self.mate, self.rings, a, g)
        broken = np.flatnonzero((a * a[self.mate] + self.square) % P)
        target = np.where(self.lengths == 5, pow(g, 5, P), pow(g, 6, P))
        bad = np.flatnonzero(products != target)
        if len(broken) == 2:
            d = broken[0]
        elif not len(broken) and len(bad) == 2:
            d = self.between.get(tuple(bad))
            if d is None:
                raise ValueError("Faults on disjoint rings")
        elif not len(broken) and not len(bad):
            return a
        else:
            raise ValueError("No single-contact correction")
        i = self.owner[d]
        rest = prod(int(a[b]) for b in self.rings[i] if b != d)
        a[d] = int(target[i]) * inv(rest) % P
        a[self.mate[d]] = -self.square * inv(a[d]) % P
        products = np.prod(np.append(a, 1)[self.indices], axis=1) % P
        if not np.array_equal(products, target):
            raise ValueError("Unresolved ring products")
        return a


def audit(mate, rings, square, a):
    checks = Checks(mate, rings, square)

    def require(recovered):
        if not np.array_equal(recovered, a):
            raise ValueError("Failed to recover the original transmissions")

    def twist(d, factor):
        b = mate[d]
        damaged = a.copy()
        damaged[d] = a[d] * factor % P
        damaged[b] = a[b] * inv(factor) % P
        require(checks.read(damaged))

    sides = np.flatnonzero(np.arange(len(mate)) < mate)
    for k, d in enumerate(sides):
        twist(d, 2 + (k % (P - 2)))
    if len(sides) == 30:
        for factor in range(2, P):
            twist(0, factor)
    changed = a.copy()
    changed[0] = 0
    require(checks.read(changed))
    require(checks.read(a, (0, 1)))
    # Reverse the local instrument at one home. Every incident pair changes.
    three = np.array([0, 1, 2, *mate[:3]])
    alternative = a.copy()
    alternative[three] = (-a[three]) % P
    if np.array_equal(alternative, a) or not np.array_equal(
        checks.read(alternative), alternative
    ):
        raise ValueError("Missing sharp ambiguity")
    return len(sides)
