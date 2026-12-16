"""One-order inference with failure as an explicit outcome on every copy."""

from dataclasses import dataclass

import numpy as np
from flint import arb, arb_mat, ctx

from .. import leaves, tomography

FLOOR = ".25"


def sample(rng, probability):
    if np.min(probability) < -2e-11 or np.max(probability) > 1+2e-11:
        raise ArithmeticError("Invalid recorded probability")
    return rng.binomial(leaves.TRIALS, np.clip(probability, 0, 1))/leaves.TRIALS


def instruments(level, reverse, family):
    return np.random.default_rng([2026120113, level, int(reverse), 57, family])


def coordinates(edges):
    owners = sorted({v for e in edges for v in e})
    return sorted(tuple(sorted((owners.index(a), owners.index(b)))) for a, b in edges)


def certificate(edges):
    return tomography.checked_rows([edges], FLOOR, coordinates(edges))


def unitary(sector, stop):
    """The registered evolution in native word order."""
    return np.column_stack([sector.evolve(stop, v) for v in np.eye(len(sector.words))])


def readings(primary, matrix):
    """Trial means in the common launch and reference convention."""
    sector = primary.sector
    _, leaves0 = tomography.setup(primary.edges)
    order = [w.index(5) for w in sector.words]
    rho = matrix[np.ix_(order, order)]
    period = len(sector.layers)
    full = unitary(sector, period)
    segments = {}
    responses = []
    for v in leaves0:
        local = next(i+1 for i, group in enumerate(sector.layers)
                     if any(v in sector.edges[j] for j in group))
        if local not in segments:
            segments[local] = unitary(sector, local)
        responses.append(segments[local][order.index(sector.owners.index(v))])
    response = np.array(responses)
    result = []
    for _ in range(tomography.STOPS):
        result.extend((response @ rho @ response.conj().T).diagonal().real)
        response = response @ full
    return np.array(result)


@dataclass
class Estimate:
    matrix: np.ndarray
    radius: float
    rate: float
    rates: int


def infer(edges, rows, measured, rate):
    """Recover subnormalized weights without the input pair, success model or tape."""
    n = len(edges)+1
    points = coordinates(edges)
    x = np.linalg.lstsq(rows, measured, rcond=None)[0]
    rho = tomography.density(x, n, points)
    with ctx.workprec(96):
        vector = arb_mat(x[:, None].tolist())
        error = arb_mat(rows.tolist())*vector-arb_mat(measured[:, None].tolist())
        norm = (vector.transpose()*vector)[0, 0].sqrt()
        residual = (error.transpose()*error)[0, 0]
        if not residual > 0:
            raise ArithmeticError("Check count residual")
        # Hoeffding and the two-sided Bernstein bound share one risk allowance.
        h = (arb(4)/arb("1e-9")).log()/leaves.TRIALS
        pad = arb("2e-11")
        total = 0
        for p in measured:
            upper = arb(float(p))+(h/2).sqrt()+pad
            total += ((2*upper*h).sqrt()+2*h/3+pad)**2
        rounding = arb(len(measured)*len(x)).sqrt()*norm*1e-10
        radius = (residual.sqrt()+total.sqrt()+rounding)/arb(FLOOR).sqrt()
        if not radius < arb(".0002"):
            raise ArithmeticError("Unresolved reconstruction")
    bound = float(radius.upper())+1e-12
    if rate <= leaves.RADIUS or abs(np.trace(rho).real-rate) > np.sqrt(n)*bound+leaves.RADIUS:
        raise ArithmeticError("Failure channel and trace disagree")
    return Estimate(rho, bound, rate, len(measured)+1)


def observe(primary, rows, rng, marked):
    matrix = primary.marked() if marked else primary.density
    frequencies = readings(primary, matrix)
    measured = sample(rng, frequencies)
    rate = sample(rng, primary.success)
    result = infer(primary.edges, rows, measured, rate)
    if np.linalg.norm(result.matrix-matrix) > result.radius:
        raise ArithmeticError("Missed the source")
    return result
