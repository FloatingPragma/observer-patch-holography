"""Keep the whole excited complement in a lower bound for vacuum launches."""

from dataclasses import dataclass
from math import exp, factorial

import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh, splu

from ..joint_price import bath
from ..pair_source import pulse


CUT = .0228
ORDER = 6


@dataclass(frozen=True)
class Spectrum:
    lower: float
    trial: float
    tail: float
    factor_error: float
    uniform_overlap: float


def axes(chart):
    """Reuse the field action, keeping all columns of the displacement."""
    curl, area = pulse.faces(chart)
    field = bath.H*curl @ diags(1/np.sqrt(area))
    values, modes = np.linalg.eigh((field.T @ field).toarray())
    if not (abs(values[0]) < 1e-12 and values[1] >= 1/400 and values[-1] <= 4/3):
        raise ValueError("Check inherited shear spectrum")
    theta = 2*np.arcsin(np.sqrt(values[1:])/2)
    shift = bath.J*np.sqrt(bath.CHI/(values[1:]*np.sin(theta)))
    return theta, field @ (modes[:, 1:]*shift)


def stars(n, edges):
    """All ordered pairs of incoming writes including the diagonal."""
    fan = [[] for _ in range(n)]
    for e, (a, b) in enumerate(edges):
        fan[a].append((b, e, -1))
        fan[b].append((a, e, 1))
    if not all(0 < len(row) <= 3 for row in fan):
        raise ValueError("Expected one to three active neighbours")
    return np.array([(j, k, e, f, r*s) for row in fan
                     for j, e, r in row for k, f, s in row]).T


def reduction(theta, alpha, edges, n, cut=CUT):
    """Vacuum block and an upper bound on the coupling through excited states."""
    a, b = edges.T
    j, k, e, f, sign = stars(n, edges)
    degree = np.bincount(edges.ravel(), minlength=n)
    if not (0 < cut < np.min(theta) and len(edges) == len(alpha)):
        raise ValueError("Need a cut below all nonzero field frequencies")

    def matrix(x, y, data):
        return coo_matrix((data, (x, y)), shape=(n, n)).tocsr()

    def gram(weight):
        z = np.empty(len(e))
        for start in range(0, len(e), 512):
            part = slice(start, start+512)
            z[part] = np.einsum("ij,ij->i", alpha[e[part]], alpha[f[part]]*weight)
        return sign*z

    g = bath.G
    size = np.einsum("ij,ij->i", alpha, alpha)
    vacuum = np.exp(-size/2)
    links = matrix(a, b, vacuum)
    block = g*(diags(degree.astype(float))-links-links.T)
    z = gram(1.)
    series = sum(z**(m-1)/(m*factorial(m)) for m in range(2, ORDER+1))
    term = gram(1/(theta-cut)) + gram(1/(theta-cut/2))*series
    loss = matrix(j, k, g*g*vacuum[e]*vacuum[f]*term)
    # Dropped terms are positive as operators. Bound their diagonals at
    # each star, then count both the star size and incident stars.
    radius = float(max(size))
    tail = (9*g*g*exp(radius)*radius**(ORDER+1) /
            (factorial(ORDER+1)*((ORDER+1)*float(min(theta))-cut)))
    return block, (loss+loss.T)*.5, tail


def factor_error(matrix):
    """Check a sparse square witness without trusting solver pivot signs alone."""
    lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
              options={"SymmetricMode": True, "Equil": False})
    if not (np.array_equal(lu.perm_c, lu.perm_r) and np.all(lu.U.diagonal() > 0)):
        raise ValueError("No positive square witness at this credit")
    root = (lu.L @ diags(np.sqrt(lu.U.diagonal()))).tocsr()[lu.perm_c, :]
    # Exact sparse integer product for the rounded factors. Every partial
    # dot product fits by Cauchy and the verified row norms.
    scale = 10**8
    if not (np.isfinite(root.data).all() and abs(root.data).max() < 3
            and np.isfinite(matrix.data).all() and abs(matrix).sum(axis=1).max() < 10):
        raise ValueError("Unresolved scale")
    root.data = np.rint(root.data*scale).astype(np.int64)
    for row in range(root.shape[0]):
        if sum(int(x)**2 for x in root.data[root.indptr[row]:root.indptr[row+1]]) > 4*scale**2:
            raise ValueError("Unsafe row norm")
    rounded = matrix.tocsr(copy=True)
    rounded.data = np.rint(rounded.data*scale**2).astype(np.int64)
    diff = rounded-root @ root.T
    worst = max(sum(abs(int(x)) for x in diff.data[diff.indptr[i]:diff.indptr[i+1]])
                for i in range(diff.shape[0]))
    return worst/scale**2 + float(abs(matrix-rounded.astype(float)/scale**2).sum(axis=1).max())


def estimate(chart, live):
    ids = {x: i for i, x in enumerate(sorted(live))}
    active = [(e, ids[x], ids[y]) for e, (x, y) in enumerate(chart.seams)
              if x in live and y in live]
    index, a, b = np.array(active).T
    theta, alpha = axes(chart)
    block, penalty, tail = reduction(theta, alpha[index], np.array([a, b]).T, len(live))
    del alpha
    shift = 1e-5
    error = factor_error(block-penalty-(CUT+shift)*eye(len(live)))
    if not error+tail < shift:
        raise ValueError("The square remainder exceeds the available margin")
    unit = np.ones(len(live))/np.sqrt(len(live))
    _, v = eigsh(block, k=1, sigma=0., v0=unit)
    trial = v[:, 0]/np.linalg.norm(v[:, 0])
    return Spectrum(CUT, float(trial @ (block @ trial)), tail, error, float(abs(trial @ unit)))
