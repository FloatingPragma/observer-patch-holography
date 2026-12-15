"""Forecast the angular dependence from separate one-source records on two rails."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ..source_motion import crossing
from . import lane
from .words import Book

COUNT = 7
TRIALS = 32_000_000
SEED = 1049


def inputs():
    """Prepare a transverse frame, then compare every signed lift of a port map."""
    u, prob, prep = crossing.projections()
    alpha = np.ones(2)/sqrt(2)
    g = crossing.group()
    lifts = np.stack([u.conj().T @ crossing.graph.generator(j, left=True) @ u
                      for j in range(len(g.table))])
    beta = lifts @ alpha
    return alpha, beta, dict(frame=prep, projection=prob, paid=lane.strict()["accepted"],
                             unit=g.unit, turn=g.central)


def singles(f, rng):
    """Use one rail. Count both seats of B on fresh copies after either one input."""
    rates = []
    for added, word in ((0, 12), (1, 13), (1, 28)):
        b = Book(2, added, offers=2)
        v = expm(-1j*COUNT*b.generator(f).toarray())[:, b.labels[word]]
        rates.append(abs(v)**2 @ b.occupied[:, 2:4])
    k = rng.binomial(TRIALS, rates)
    radius = 2*sqrt(log(2*12/.01)/(2*TRIALS))
    a, b = (k[1:]-k[0])/TRIALS
    if np.min([a, b]) <= radius:
        raise ValueError("Unresolved occupation increments")
    visibility = []
    for err in (-radius, radius):
        visibility.append(float((a+err) @ (b[::-1]+err)))
    return dict(field=f, hits=k.tolist(), distinct=visibility)


def forecast():
    a, b, prep = inputs()
    overlap = abs(b @ a.conj())**2
    rng = np.random.default_rng(SEED)
    rows = []
    for f in (0, -1):
        row = singles(f, rng)
        factor = np.clip(1-overlap, 0., 1.)
        row["intervals"] = np.outer(factor, row["distinct"]).tolist()
        rows.append(row)
    return dict(count=COUNT, trials=TRIALS, seed=SEED, preparation=prep, rows=rows)


# Compare the product of the two occupation numbers (0 through 4) on independent
# blank, first, second and both preparations, over every chart setting and field.
REPLAY_SEED = 1051
BOUND = sqrt(32*log(2*2*120/.01)/TRIALS)+1e-8
