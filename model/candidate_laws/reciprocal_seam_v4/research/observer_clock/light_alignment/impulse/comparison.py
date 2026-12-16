"""Check scalar bounds for all internal transports on the measured chart."""

from fractions import Fraction
from math import ceil

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from .ruler import SCALE, RADIUS


UNIT = 10**6
G_MIN = Fraction(78539816, 10**8)
G_MAX = Fraction(78539817, 10**8)


def determinant(a):
    x, y, z = a[0]
    _, d, e = a[1]
    _, _, f = a[2]
    return x*(d*f-e*e)+y*(e*z-y*f)+z*(y*e-d*z)


def local(columns):
    """Certify the loss from the second moment by a three by three square."""
    vectors = np.array(columns, dtype=np.int64)
    gram = vectors.T @ vectors
    eigen = np.linalg.eigvalsh(gram/SCALE**2)[-1]
    eta = ceil(1.5*UNIT*eigen)+1
    matrix = eta*SCALE**2*np.eye(3, dtype=object)-UNIT*gram.astype(object)
    # Strict Sylvester pivots. The linear solve only sets a proposal.
    den = determinant(matrix)
    if not (matrix[0, 0] > 0 and matrix[0, 0]*matrix[1, 1] > matrix[0, 1]**2 and den > 0):
        raise ValueError("Check local second moment")
    r = vectors.sum(axis=0).astype(object)
    num = determinant(matrix+np.outer(r, r))-den
    return Fraction(eta, UNIT), Fraction(eta*num, den)


def certify(diag, links, target):
    """Use a positive column to check a scalar form in integer arithmetic."""
    n = len(diag)
    entries = {(i, i): a for i, a in enumerate(diag)}
    for (i, j), weight in links.items():
        # A negative difference weight costs at worst (norm_i+norm_j)^2.
        entries[i, i] += weight
        entries[j, j] += weight
        entries[i, j] = entries[j, i] = -abs(weight)
    row, col = zip(*entries)
    a = coo_matrix((list(entries.values()), (row, col)), shape=(n, n)).tocsc()/UNIT
    a.setdiag(a.diagonal()-target)
    trial = splu(a.tocsc()).solve(np.ones(n))
    if not np.all(np.isfinite(trial) & (trial > 0)):
        raise ValueError("No positive comparison at this cut")
    v = [max(1, round(float(x)*10**12)) for x in trial]
    y = [0]*n
    for (i, j), weight in entries.items():
        y[i] += weight*v[j]
    return min(a//b for a, b in zip(y, v, strict=True))/UNIT


def scalar(points, edges, lower, ticks, half=False):
    """Return a lower bound on K-2B/3 and an upper bound on K."""
    if len(lower) != len(points) or int(np.max(abs(points))) > RADIUS*SCALE:
        raise ValueError("Check position and price domains")
    steps = [{} for _ in points]
    for i, j in edges.tolist():
        if j in steps[i] or i == j:
            raise ValueError("Expected distinct links")
        steps[i][j] = points[i]-points[j]
        steps[j][i] = points[j]-points[i]
    if not all(1 <= len(s) <= 3 for s in steps):
        raise ValueError("Check active ports")
    div = 2 if half else 1
    credit = Fraction(185 if half else 218, 1000)
    low, high = G_MIN/div, G_MAX/div
    info = [local(list(row.values())) for row in steps]
    penalty = Fraction(2, 3)*high**2

    def scaled(x):
        return x.numerator*UNIT//x.denominator

    floor, ceiling, curvature = [], [], []
    left, right, straight = {}, {}, {}
    longest = 0
    for i, row in enumerate(steps):
        eta, tau = info[i]
        potential = Fraction(int(lower[i]), ticks)-credit
        total = 0
        for j, d in row.items():
            size = Fraction(int(d @ d), SCALE**2)
            total += size
            longest = max(longest, size)
            if i < j:
                left[i, j] = scaled(50*low-high*size-penalty*(eta+info[j][0]))
                right[i, j] = scaled(low*(32+size))
                straight[i, j] = scaled(32*low-high*size)
        floor.append(scaled(low*total+50*potential-penalty*tau))
        ceiling.append(scaled(-high*total+32*potential))
        curvature.append(scaled(low*total+32*potential))
    if longest > 25:
        raise ValueError("Recheck the finite reserve")
    return dict(lower=certify(floor, left, .3), upper=-certify(ceiling, right, -12),
                curvature_floor=certify(curvature, straight, .5),
                negative_links=sum(x < 0 for x in left.values()), max_step2=float(longest))
