"""Join two three-contact guides at their vacant A ends by a reversible conversion."""

from math import sqrt

import numpy as np
from scipy.sparse import bmat, csr_matrix, eye, kronsum
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip.contact import Tip
from ..electric_source import source
from ..matched_supply.machine import Machine
from ..open_guide.balance import pairs
from ..pair_conversion import contact
from . import plan


class Arm(Machine):
    """Use the same occupation matrices in the charge-reversed basis on the second arm."""

    def __init__(self, number, fields, *, graded=True):
        self.settings = fields
        super().__init__(2, number, 0, graded=graded)

    def tip_records(self, tail, biases, sites):
        meters = [Tip(t, b, f, 3) for t, b, f in
                  zip(self.book.occupied[:, 1::2].T, sites, self.settings, strict=True)]
        return meters, np.column_stack([x.bits*x.delta.sum() for x in meters])

    def electric(self, mask):
        if mask:
            raise ValueError("No second tip supply")
        return (self.prices+self.raw.sum(axis=1))/PHASE_DENOMINATOR


def create(off, on, r, sign=1):
    """Insert a lower in the sum of the two outer homes or tips with its ordering sign."""
    if r not in (0, 1) or sign not in (-1, 1):
        raise ValueError("Invalid source port or relative sign")
    a, b = off.book, on.book
    v = np.zeros((len(b.words), len(a.words)))
    for i, weight in ((r, 1), (4+r, sign)):
        j = np.flatnonzero(a.occupied[:, i] == 0)
        k = b.labels[a.words[j]+(1 << i)]
        parity = 1-2*(a.occupied[j, :i].sum(axis=1) % 2)
        v[k, j] = weight*parity/sqrt(2)
        # Index zero is the replaced source link. All other spine changes need payment.
        for x, y in zip(off.spine[1:], on.spine[1:], strict=True):
            for u, w in zip(j, k, strict=True):
                if x.fields[u] == y.fields[w]:
                    continue
                ra = x.rail
                if (ra.move(x.positions[u], x.fields[u], y.fields[w]) != y.positions[w]
                        or ra.move(y.positions[w], y.fields[w], x.fields[u]) != x.positions[u]):
                    raise ValueError("Unfunded insertion on the path")
    return v


def rotate(device):
    """Recombine the outer modes at the near contact, on both blank and loaded arms."""
    b = device.book
    u = np.eye(len(b.words))
    for j in (0, 1):
        a, c, signs = pairs(b, j, j+4)
        s = signs[:, None]
        u[a], u[c] = (u[a]+s*u[c])/sqrt(2), (u[c]-s*u[a])/sqrt(2)
    return u


def connector():
    """The occupied alternative inserts one physical lower and one conjugate lower."""
    links = source.LINKS
    if source.channels(links) != (5,):
        raise ValueError("Missing or ambiguous source channel")
    start = source.check(0, (0, 0), links, (0, 0))
    end = source.check(5, (0, 0), links, (0, 0))
    if source.square(start) != source.square(end):
        raise ValueError("Unpaid source")
    return RATE*contact.CONVERT[0, contact.BASIS.index(5)]


class Pair:
    """225 vacuum-sector words plus 400 one-pair words. The colour has two end stops."""

    def __init__(self, *, sign=1, graded=True):
        self.arms = [[Arm(k, fields, graded=graded) for k in (0, 1)]
                     for fields in ((1, -2, 0), (3, 1, -1))]
        self.modes = [(create(a, b, 0), create(a, b, 1)) for a, b in self.arms]
        self.add = np.kron(*(create(a, b, 0, sign) for a, b in self.arms))
        self.blocks = []
        for j in (0, 1):
            left, right = [arm[j].generator(0) for arm in self.arms]
            self.blocks.append(kronsum(right, left, format="csr"))
        inputs = [arm[0].book.labels[12] for arm in self.arms]
        self.widths = [len(d.book.words) for d in self.arms[0]]
        self.initial = np.zeros(sum(b.shape[0] for b in self.blocks))
        self.initial[inputs[0]*self.widths[0]+inputs[1]] = 1.

    def generator(self, n, *, even=0., odd=0., blocked=False):
        a, b = self.blocks
        high, low = source.supply(n)
        price = (source.square(high)-source.square(low))/PHASE_DENOMINATOR
        extra = sum(even+odd*source.charge(s) for s in (5, -5))
        c = csr_matrix(self.add*(0. if blocked else connector()))
        return bmat([[a+price*eye(a.shape[0]), c.T], [c, b+extra*eye(b.shape[0])]],
                    format="csr")

    def launch(self, n, **changes):
        h = self.generator(n, **changes)
        y = expm_multiply(-1j*plan.COUNT*h, self.initial)
        if abs(np.linalg.norm(y)-1) > 1e-10:
            raise ValueError("Incomplete preparation")
        a, b = self.widths
        return y[:a*a].reshape(a, a), y[a*a:].reshape(b, b)


def outcomes(pair, trial):
    """Rotate to the two even modes on each side. Include every other occupation."""
    blank, y = trial
    ps = []
    for a, b in pair.modes:
        x, z = a @ a.T, b @ b.T
        ps.append((x-x@z, z-z@x))
    channels = [np.linalg.norm(l @ y @ r.T)**2 for l in ps[0] for r in ps[1]]
    p = np.array([np.linalg.norm(blank)**2, *channels])
    if sum(p) > 1+1e-10:
        raise ValueError("Incompatible joint outcomes")
    return np.r_[p, max(0., 1-sum(p))]
