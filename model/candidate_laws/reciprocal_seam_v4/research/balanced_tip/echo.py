"""Meter a specified local change of exposure by its integer delay fringes."""

from math import comb, log, sin, sqrt

import numpy as np
from scipy.sparse import coo_matrix

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..matched_supply import local_work
from . import plan
from .contact import Guide


def exposure(c, contact, share):
    """Keep the contact term and a share of each of its incident active bridges."""
    b = c.book
    h = c.generator(0).tocoo()
    i = 2*contact
    edge = 3 << i
    jumps = b.words[h.row] ^ b.words[h.col]
    scale = np.where(jumps == edge, 1., np.where(jumps & edge, share, 0.))
    z = coo_matrix((h.data*scale, (h.row, h.col)), shape=h.shape).tocsr()
    # The reference carries the empty tip field and the common bridge scalar.
    equal = b.occupied[:, i] == b.occupied[:, i+1]
    parity = np.where(equal, (-1)**contact*(1-2*b.occupied[:, i]), 0)
    z.setdiag(RATE*(1-parity)+c.raw[:, contact]/PHASE_DENOMINATOR)
    return z


def fringes(c, arm, q):
    """One local delay against storage on fresh copies. Use the actual occupied sectors."""
    h = exposure(c, q["contact"], q["share"])
    rows = []
    peak = 0.
    for k, x in enumerate(arm):
        ids = np.flatnonzero(c.book.left == k)
        e, v = np.linalg.eigh(h[ids][:, ids].toarray())
        peak = max(peak, float(abs(e).max()))
        if peak > plan.ECHO_LIMIT:
            raise ValueError("Unresolved price branch")
        t = np.arange(1, plan.ECHO_ORDER+1)
        p = abs(v.T @ x[ids])**2
        rows.append(abs(1+1j*np.exp(-1j*np.outer(t, e)))**2 @ p / 4)
    return np.array(rows), peak


def interval(k, total):
    """The inverse receives only sign counts and the predeclared bandwidth."""
    m, limit, n = plan.ECHO_ORDER, plan.ECHO_LIMIT, plan.ECHO_TRIALS
    w = np.array(plan.weights(m))
    rem = limit*(2*sin(limit/2))**(2*m)/comb(2*m, m)
    amount = float(2*(k[1]-k[0]) @ w/n)
    error = 2*sqrt(log(2*total/.01)*float(w @ w)/n)+2*rem+1e-8
    return amount-error, amount+error


def sample():
    prediction = plan.echoes()
    rng = np.random.default_rng(plan.ECHO_SEED)
    start, first, last = [Guide(v) for v in ((0,)*6, plan.FIRST, plan.SECOND)]
    arms, _ = local_work.prepare(start, (0, 0), spread=False)
    rows = []
    for q in prediction:
        t = q["tick"]
        c = first if t <= plan.TURN else last
        signals = []
        for j, x in enumerate(arms):
            y = first.evolve(x, j, [min(t, plan.TURN)])[0]
            if t > plan.TURN:
                y = last.evolve(y, j, [t-plan.TURN])[0]
            signals.append(y)
        rates, peak = fringes(c, signals, q)
        hits = rng.binomial(plan.ECHO_TRIALS, rates)
        a, b = interval(hits, len(prediction))
        passed = a-q["tolerance"] <= q["value"] <= b+q["tolerance"]
        rows.append(dict(**q, peak=peak, counts=hits.tolist(), work=(a, b), passed=bool(passed)))
    return dict(seed=plan.ECHO_SEED, trials=plan.ECHO_TRIALS, rows=rows)
