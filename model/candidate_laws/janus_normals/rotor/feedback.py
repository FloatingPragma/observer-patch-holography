"""An analytic feedback policy for Janus Normals, separate from the settlements."""
from math import sqrt

import numpy as np

from .. import law
from . import service


D = 1/sqrt(5)
FLOOR = (93-40*sqrt(5))/1298
G = (1-6*FLOOR)/(3+sqrt(5))
A = G+FLOOR
B = (1-A-2*G)/5
H = (1+4*A)/5
L = (2-2*H-4*G/5)/5
SHARE = 5*((L-D*H)/D+FLOOR+(1-FLOOR)/5)/(4*(1-6*FLOOR))


def projections(u):
    """Mean verdict from the actual sign table for each old and new direction."""
    signs = np.array([service.odd(u, r) for r in law.PORTS])
    table = np.array(law.SIGN)
    weights = np.zeros_like(table, dtype=float)
    for q in law.PORTS:
        weights[q, law.SMALL[q]] = (3-sqrt(5))/10
        weights[q, law.LARGE[q]] = (sqrt(5)-1)/10
    return signs@(weights*table).T


def lines(u):
    return [u]+[q for q in law.PORTS if 0 < law.dot(u, q) < 1]


def policy(u):
    """Rows are signed inputs. Columns are lines oriented toward u."""
    answers = projections(u)[:, lines(u)[1:]]
    probs = np.full((12, 6), FLOOR)
    for r in law.PORTS:
        z = law.dot(r, u)
        if abs(z) == 1:
            probs[r, 0] = A+z*G
            probs[r, 1:] = (1-probs[r, 0])/5
            continue
        row = answers[r]
        best = abs(row-max(row)) < 1e-10
        probs[r, 0] = B+z*G
        extra = 1-probs[r, 0]-5*FLOOR
        share = 1 if z > 0 else SHARE
        probs[r, 1:] += extra*((1-share)/5+share*best/best.sum())
    return probs


def transition(u, choices):
    """Probabilities for each signed next answer, including the fresh probe."""
    q = lines(u)
    means = projections(u)[:, q]
    result = np.zeros((12, 12))
    result[:, q] = choices*(1+means)/2
    result[:, [law.network.opp[k] for k in q]] = choices*(1-means)/2
    return result


if __name__ == "__main__":
    for axis in law.PORTS:
        choices = policy(axis)
        channel = transition(axis, choices)
        overlap = np.minimum(channel[:, None, :], channel[None, :, :]).sum(axis=2)
        print(axis, 6*choices.min(), np.linalg.matrix_rank(choices), 1-overlap.min())
