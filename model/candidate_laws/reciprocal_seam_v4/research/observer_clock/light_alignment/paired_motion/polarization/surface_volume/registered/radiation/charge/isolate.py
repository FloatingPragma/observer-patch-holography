"""Enclose the electrostatic self cost on a single defective plane times a line."""

from fractions import Fraction as F
from math import isqrt

import numpy as np
from flint import arb, ctx
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve

from . import geometry as geo

SCALE = 2**31
TOL = F(3, 10**6)


def square(layer):
    """Cut the horizontal period. The open and grounded sides bound all returns."""
    width = layer.side
    incidence = layer.divergence.tocsc()
    nodes = incidence.shape[0]
    x, y = np.unravel_index(np.arange(nodes) % (width*width), (width, width))
    i, j = incidence.indices.reshape(-1, 2).T
    wrap = (abs(x[i]-x[j]) > 1) | (abs(y[i]-y[j]) > 1)
    inner = incidence[:, ~wrap].tocsr()
    open_side = (inner @ inner.T).astype(np.int64)
    outer = np.bincount(np.r_[i[wrap], j[wrap]], minlength=nodes)
    grounded = open_side+sparse.diags(outer, dtype=np.int64, format="csr")
    if len(i[wrap]) != 2*width:
        raise ValueError("A known cut meets the guard boundary")
    # Reach a fully enrolled quadrant without using any of its internal edges.
    start = width//2+17
    anchor = start*width+width//2
    degree = np.diff(layer.divergence.indptr)
    if start >= width-1 or np.any(degree[x >= start] != 3):
        raise ValueError("Check the open quadrant")
    use = ~wrap & ((x[i] < start) | (x[j] < start))
    adj = sparse.coo_matrix((np.ones(use.sum()), (i[use], j[use])), shape=(nodes, nodes))
    distances = shortest_path(adj.tocsr(), directed=False, indices=anchor, unweighted=True)
    sites = [layer.owners[a] for a, _ in geo.GATES]
    lead = int(max(distances[sites]))
    rhs = np.zeros((nodes, 2), dtype=np.int64)
    rhs[sites, [0, 1]] = 1
    return open_side, grounded, rhs, lead


def sandwich(lap, rhs, v):
    """Rational lower response matrix and an upper correction from the residual."""
    operator = lap+sparse.eye(len(rhs), format="csr")*float(v)
    raw = spsolve(operator.tocsc(), rhs.astype(float))
    if not np.all(abs(raw) < 2**24):
        raise ValueError("Check range before integer stencil")
    trial = np.rint(SCALE*raw).astype(np.int64)
    # Row absolute sum at most six. Use arbitrary precision for the scaled products.
    a, b = v.numerator, v.denominator
    x = trial.astype(object)
    residual = (SCALE*rhs-lap @ trial).astype(object)*b-a*x
    energy = (rhs.T @ x)*(SCALE*b) + x.T @ residual
    if energy[0, 1] != energy[1, 0]:
        raise ValueError("Check reciprocity")
    lower = [F(t, SCALE**2*b) for t in (energy[0, 0], energy[1, 1], energy[0, 1])]
    error = F(sum((residual**2).ravel()), SCALE**2*b*a)
    return lower, error


def root_upper(x):
    if x < 0:
        raise ValueError("Inconsistent matrix inequalities")
    return F(1+isqrt((x.numerator << 80)//x.denominator), 2**40)


def enclose(width=48, cut=16):
    """Return rigorous outer intervals for A, R and the difference R minus A."""
    if cut < 1:
        raise ValueError("Choose positive dyadic cutoff")
    layer = geo.build(width)
    opened, grounded, rhs, lead = square(layer)
    lower, upper = [F()]*3, [F()]*3
    for m in range(-cut, cut+1):
        u = F(2)**m
        rate = 4*u*u/(1+u*u)
        weight = u/(1+u*u)
        lo, _ = sandwich(grounded, rhs, rate)
        hi, error = sandwich(opened, rhs, rate)
        cap = lead+3*(1+max(0, -m))
        for k in (0, 1):
            lower[k] += weight*lo[k]
            upper[k] += weight*min(cap, hi[k]+error)
        # Both intervals share the same exterior. Bound the missing cross term.
        total = hi[0]+hi[1]-lo[0]-lo[1]+2*error
        cross = 2*(hi[2]-lo[2])
        correction = root_upper(min(total+cross, 4*cap)*(total-cross))
        lower[2] += weight*(lo[1]-lo[0]-correction)
        upper[2] += weight*(lo[1]-lo[0]+correction)
    # Low tail from the fan, high tail from 1/v. Both diagonal sums are positive.
    tail = F(lead+3*(cut+3), 2**cut)+F(1, 4*2**cut)
    upper = [x+tail for x in upper]
    lower[2] -= tail
    # Outward bounds for 2 log(2)/pi. Convert to units of one lower at chi=1/108.
    c, d = F(4412712003, 10**10)/12, F(4412712004, 10**10)/12
    a, b = c/(1+TOL), d/(1-TOL)
    result = [(lo*a, hi*b) for lo, hi in zip(lower[:2], upper[:2], strict=True)]
    loss = TOL*(result[0][1]+result[1][1])
    result.append((min(c*lower[2], d*lower[2])-loss,
                   max(c*upper[2], d*upper[2])+loss))
    return result


def homogeneous():
    """Same lower and field with every horizontal seam enrolled. No period."""
    with ctx.workprec(192):
        half = arb(1)/2
        step = arb(2).log()/2
        pi = arb.pi()
        ratio = (-pi**2/step).exp()
        alias = 4*ratio/(1-ratio)
        lo = hi = arb(0)
        cutoff = 96
        for m in range(-cutoff, cutoff+1):
            u = (m*step).exp()
            s = 3+4*u*u/(1+u*u)
            a = ((s-3)*(s+1)).sqrt()/(s-1)
            b = ((s+3)*(s-1)).sqrt()/(s+1)
            for _ in range(12):
                a, b = (a*b).sqrt(), (a+b)*half
            weight = u/(1+u*u)*s/(s*s-1)
            lo += weight/b
            hi += weight/a
        r = half.sqrt()
        # Low side by the fan with no lead and cost at most 3(1+j) at m=−j.
        tail = r**(cutoff+1)/(1-r)*(3*(cutoff+2+r/(1-r))+half/2)
        factor = step/(6*pi)
        return factor*lo/(1+alias), factor*(hi+tail)/(1-alias)


if __name__ == "__main__":
    print("uniform", homogeneous())
    for side in (48, 96):
        print(side, [(float(lo), float(hi)) for lo, hi in enclose(side)])
