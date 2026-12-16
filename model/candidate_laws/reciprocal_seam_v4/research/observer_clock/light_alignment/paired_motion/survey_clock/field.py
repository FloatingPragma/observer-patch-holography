"""Standing electric prices and dipoles from the registered moves only."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np
from scipy.linalg import solve
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

from ..bulk import repeat


@dataclass(frozen=True)
class Field:
    lap: object
    weights: np.ndarray
    dipoles: np.ndarray
    cost: float
    prices: dict
    flat: np.ndarray


def network(data, singles):
    i, j = data.edges.T
    weights = np.where(data.count == 1, singles, 1)
    n = len(data.reports)
    if singles < 1:
        raise ValueError("An active path needs positive capacity")
    a = coo_matrix((weights, (i, j)), shape=(n, n)).tocsr()
    a = a+a.T
    return (diags(a @ np.ones(n))-a).tocsr(), weights


def selected(matrix, levels, edges):
    """Eliminate successive levels and recover only diagonal and incident entries."""
    i, j = edges.T
    if np.max(abs(levels[i]-levels[j])) > 1:
        raise ValueError("A move skips a layer")
    groups = [np.flatnonzero(levels == k) for k in np.unique(levels)]
    diagonal = np.empty(len(levels))
    incident = np.full(len(i), np.nan)
    slots = np.empty(len(levels), int)
    factors = []
    correction = 0.
    for k, row in enumerate(groups):
        slots[row] = np.arange(len(row))
        block = matrix[row, :]
        pivot = block[:, row].toarray()-correction
        inv = solve(pivot, np.eye(len(row)), assume_a="pos")
        factor = None
        if k+1 < len(groups):
            link = block[:, groups[k+1]]
            factor = inv @ link
            correction = link.T @ factor
        factors.append((inv, factor))
    outer = None
    for row, (inv, factor) in reversed(list(zip(groups, factors))):
        level = levels[row[0]]
        block = inv
        if outer is not None:
            cross = -factor @ outer
            block = inv-cross @ factor.T
            for u, v in ((i, j), (j, i)):
                mask = (levels[u] == level) & (levels[v] == level+1)
                incident[mask] = cross[slots[u[mask]], slots[v[mask]]]
        diagonal[row] = np.diag(block)
        mask = (levels[i] == level) & (levels[j] == level)
        incident[mask] = block[slots[i[mask]], slots[j[mask]]]
        outer = block
    if not np.isfinite(incident).all():
        raise ValueError("Missing voltage")
    return diagonal, incident


def recover(data, optical, singles=3):
    lap, w = network(data, singles)
    cost = repeat.serial()
    x = data.optics if optical else data.positions
    site = np.rint(x @ np.linalg.inv(repeat.BASIS)).astype(int)
    np.testing.assert_allclose(site @ repeat.BASIS, x, rtol=0, atol=1e-8)
    levels = site[:, 0] if optical else -site[:, 1]
    n = len(x)
    ground = np.zeros(n)
    ground[0 if optical else -1] = 1.
    matrix = lap+diags(ground)
    diag, edge = selected(matrix, levels, data.edges)
    i, j = data.edges.T
    resistance = diag[i]+diag[j]-2*edge
    if np.min(resistance) <= 0 or np.max(w*resistance) > 1+1e-10:
        raise ValueError("Invalid dipole cost")
    np.testing.assert_allclose(w @ resistance, n-1, rtol=0, atol=1e-8)
    flat = 1-np.bincount(np.r_[i, j], np.tile(w*resistance, 2))/2
    np.testing.assert_allclose(flat.sum(), 1., rtol=0, atol=1e-8)
    solver = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A")
    prices = {}
    for key, weight in (("booking", np.ones(n)), ("path", lap.diagonal()), ("signed", flat)):
        p = weight/weight.sum()
        v = solver.solve(p)
        prices[key] = cost*(diag-2*v+p @ v)
    np.testing.assert_allclose(prices["signed"], prices["signed"][0], rtol=0, atol=1e-8)
    return Field(lap, w, cost*resistance, cost, prices, flat)


def obstruction(data, model):
    """Short every site except the two terminals to get a lower bound."""
    i, j = data.edges.T
    d = model.lap.diagonal().astype(int)
    w = model.weights
    num = w*(d[i]+d[j]-2*w)
    den = d[i]*d[j]-w*w
    if min(den) <= 0:
        raise ValueError("Need at least three connected bookings")
    bound = np.bincount(np.r_[i, j], np.tile(num/den, 2))
    complete = np.bincount(data.edges.ravel()) == 16

    def witness(sites):
        k = int(sites[np.argmax(((bound-2)/d)[sites])])
        chosen = np.flatnonzero((i == k) | (j == k))
        score = sum(Fraction(int(num[e]), int(den[e])) for e in chosen)
        margin = (score-2)/int(d[k])
        return dict(report=int(data.reports[k]), degree=int(d[k]), ratio=str(margin),
                    price=float(margin)*model.cost, exact=float(-2*model.flat[k]/d[k])*model.cost)

    return dict(local=int(sum(bound > 2+1e-10)), full=int(sum((bound > 2+1e-10) & complete)),
                negative=int(sum(model.flat < -1e-9)),
                negative_full=int(sum((model.flat < -1e-9) & complete)),
                any_site=witness(np.arange(len(d))), complete=witness(np.flatnonzero(complete)))


def local_bound(data, model, maximum=2):
    """Integer trial voltages lower-bound the weighted dipole sum on complete stars."""
    lap = model.lap.astype(np.int64)
    if (lap != model.lap).nnz or max(lap.diagonal()) > 24 or len(data.reports) > 2**14:
        raise ValueError("Check integer work bounds")
    degree = np.bincount(data.edges.ravel())
    scale = 2**18
    counts = np.zeros(maximum+1, int)
    margins = []
    for k in np.flatnonzero(degree == 16):
        hits = lap.indices[lap.indptr[k]:lap.indptr[k+1]]
        ends = hits[hits != k]
        rows = np.sort(hits)
        for radius in range(1, maximum+1):
            part = lap[rows, :]
            block = part[:, rows]
            i = np.searchsorted(rows, k)
            j = np.searchsorted(rows, ends)
            weights = -block[i, j].toarray().ravel()
            source = np.zeros((len(rows), len(j)))
            source[i] = 1.
            source[j, np.arange(len(j))] = -1.
            if len(rows) == len(degree):
                raise ValueError("Grounded exterior required")
            solution = solve(block.toarray(), source, assume_a="pos")
            if not np.all(abs(solution) <= 1.01):
                raise ValueError("Check voltage scale")
            v = np.rint(scale*solution).astype(np.int64)
            value = (2*scale*(v[i]-v[j, np.arange(len(j))])-np.sum(v*(block @ v), axis=0))
            margin = int(weights @ value)-2*scale**2
            if margin > 0:
                margins.append(margin)
                counts[radius] += 1
                break
            rows = np.unique(part.indices)
        else:
            counts[0] += 1
    return dict(by_radius=counts.tolist(), minimum=min(margins, default=0), scale=scale)
