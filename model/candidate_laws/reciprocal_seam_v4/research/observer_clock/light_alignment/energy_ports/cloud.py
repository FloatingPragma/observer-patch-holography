"""One additional charge column in the full oscillator space."""

from dataclasses import dataclass
from math import hypot, sqrt

import numpy as np
from scipy.sparse import eye

from ..joint_price import bath
from ..return_field import comparison as purchase, reference


@dataclass(frozen=True)
class Response:
    vacuum: np.ndarray
    population: np.ndarray
    norm: float
    field: float
    hopping: float


def packets(data, alpha, trial):
    """The excited part of H applied to the vacuum column, as real displacements."""
    n = len(trial)//2
    spin = trial.reshape(n, 2, 1)
    labels = np.zeros((n, 4), dtype=int)
    amps = np.zeros((n, 4, 2), dtype=complex)
    slot = np.ones(n, dtype=int)
    for k, (a, b) in enumerate(data.edges):
        for i, j, sign, rotation in ((a, b, 1, data.turns[k]), (b, a, -1, data.turns[k].conj().T)):
            labels[j, slot[j]] = sign*(k+1)
            amps[j, slot[j]] = -bath.G*(rotation @ spin[i]).ravel()
            slot[j] += 1
    norm2 = np.r_[0., np.einsum("ij,ij->i", alpha, alpha)]
    amps[:, 0] = -np.einsum("ij,ijk->ik", np.exp(-norm2[abs(labels)]/2), amps)
    return labels, amps


def response(data, theta, alpha, trial):
    """All overlaps and prices include every occupation of the modes in theta."""
    labels, amps = packets(data, alpha, trial)
    table = np.vstack([np.zeros((1, len(theta))), alpha])

    def batch(rows):
        index = labels[rows]
        return table[abs(index)]*np.sign(index)[:, :, None]

    def product(a, b):
        return np.einsum("ikm,ilm->ikl", a.conj(), b)

    def gram(a, b):
        return np.exp(product(a, b)-np.einsum("ikm,ikm->ik", a, a)[:, :, None]/2
                      -np.einsum("ilm,ilm->il", b, b)[:, None, :]/2)

    size = 256
    n = len(amps)
    pop = np.empty(n)
    field = 0.
    for start in range(0, n, size):
        part = slice(start, start+size)
        u = batch(part)
        weights = product(amps[part], amps[part]).real*gram(u, u)
        pop[part] = weights.sum(axis=(1, 2))
        field += float((weights*product(u*theta, u)).sum())

    total = float(pop.sum())
    if not (min(pop) >= -1e-13 and total > 1e-12):
        raise ValueError("Check norm of the excited column")
    hop = 0.
    for start in range(0, len(alpha), size):
        part = slice(start, start+size)
        a, b = data.edges[part].T
        moved = np.einsum("ijk,ilk->ilj", data.turns[part], amps[a])
        weight = product(amps[b], moved).real*gram(batch(b), batch(a)+alpha[part, None, :])
        hop += float((pop[a]+pop[b]-2*weight.sum(axis=(1, 2))).sum())
    prob = (abs(trial.reshape(n, 2))**2).sum(axis=1)
    return Response(prob, pop/total, sqrt(total), field/total, bath.G*hop/total)


def choose(column, block, trial, prices):
    """Lower direction in the two-column span. Only the equal-holder setting enters."""
    a = float(np.vdot(trial, block @ trial).real+column.vacuum @ prices)
    b = column.field+column.hopping+float(column.population @ prices)
    off = 2*column.norm
    return -off/(b-a+hypot(b-a, off))


def bill(column, block, trial, lo, hi, ratio, half):
    scale = .5 if half else 1.
    pad = purchase.PAD/reference.TICKS
    midpoint = (hi+lo)/(2*reference.TICKS)
    width = max((hi-lo)/(2*reference.TICKS))+pad
    static = purchase.diagonal(midpoint)
    h = scale*block+static
    a = float(np.vdot(trial, h @ trial).real)
    b = column.field+scale*column.hopping+float(column.population @ midpoint)
    off = scale*column.norm
    error = float(width+scale*purchase.ANGLE)
    correction = (2*ratio*off+ratio**2*(b-a))/(1+ratio**2)
    upper = a+correction+error
    # Lower bound for every column in the placement-minimum subspace.
    _, _, lowest = purchase.vacuum_trial(h, .14)
    vacuum = lowest-.00001
    residual = purchase.square(h, vacuum, margin=.000005)
    floor = vacuum-error
    return dict(upper=upper, vacuum=floor, residual=residual,
                vacuum_mean=a, coupling=off, separation=floor-upper)


def offer(row, credit, low, ratio):
    """Success from the mixed source and the original source by projection distance."""
    if not credit > low:
        raise ValueError("Check credit against spectral floor")
    mixed = max(0., (credit-row["upper"])/(credit-low))
    original = max(0., sqrt(mixed*(1+ratio**2))-abs(ratio))**2
    return dict(credit=credit, mixture=mixed, original=original,
                vacuum_refuses=bool(row["vacuum"] > credit))
