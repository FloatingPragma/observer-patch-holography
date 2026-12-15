"""Audit the two guide factors and compare both outputs after a second transfer."""

from math import log, pi, sqrt

import numpy as np
from scipy.sparse import eye, kron

from ...dynamics import PHASE_DENOMINATOR, RATE
from .closed import Closed
from .machine import Machine

BANKS = ((False, False), (True, False), (False, True), (True, True))


def audit(f, other):
    """Use the complement word for the right half. Compare the entire restricted operator."""
    c = Closed(f, other)
    b = c.book
    h = c.generator(0)
    d, q = [(9+6*i)/PHASE_DENOMINATOR for i in (f, other)]
    offset = d-2*q-2*RATE
    rows = []
    for k in (0, 1, 2):
        a = Machine(2, k, f, offers=2, other=other)
        r = Machine(2, k, other, offers=2, other=f)
        left, right = a.generator(0), r.generator(0)
        w = a.book.words
        ids = b.labels[w[:, None]+((63-w[None, :]) << 6)].ravel()
        if not np.array_equal(np.sort(ids), np.flatnonzero(b.left == k)):
            raise ValueError("Missing or repeated word in the complementary booking")
        p = eye(len(w))
        target = kron(left, p)+kron(p, right)+offset*eye(len(ids))
        error = float(abs(h[ids][:, ids]-target).max())
        rows.append(dict(transfers=k, words=len(ids), residual=error))
    return dict(field=f, other=other, offset=offset, resources=c.resource(), rows=rows)


def prepare(c, far, near):
    """Route the first transfer outward and refill the donating home before the second."""
    x = np.zeros(len(c.book.words))
    x[c.book.labels[c.book.blank]] = 1.
    if far:
        c.rotate(x, 4, -pi/2)
        for i in (0, 2, 0, 6, 8, 6):
            c.rotate(x, i, pi/2)
    if near:
        c.rotate(x, 4, -pi/2)
    return x


def rates(c):
    rows = []
    for far, near in BANKS:
        x = prepare(c, far, near)
        y = c.evolve(x, int(far)+int(near), [7])[0]
        occupied = c.book.occupied
        codes = (occupied[:, 2]*occupied[:, 3]
                 +2*(1-occupied[:, 8])*(1-occupied[:, 9]))
        rows.append(np.bincount(codes, weights=abs(y)**2, minlength=4))
    return np.array(rows)


def sample(f=0, trials=8_000_000, seed=1123):
    actual = rates(Closed(f, f))
    other = rates(Closed(f, f, graded=False))
    rng = np.random.default_rng(seed)
    k = np.array([rng.multinomial(trials, p/sum(p)) for p in actual])
    signs = np.array([1., -1., -1., 1.])
    observed = np.array([[0, 1, 0, 1], [0, 0, 1, 1]])
    error = 4*sqrt(log(2*8/.01)/(2*trials))+1e-8
    return dict(field=f, seed=seed, trials=trials, rates=actual.tolist(), hits=k.tolist(),
                contrasts=(signs @ k @ observed.T/trials).tolist(), error=error,
                altered=(signs @ other @ observed.T).tolist())
