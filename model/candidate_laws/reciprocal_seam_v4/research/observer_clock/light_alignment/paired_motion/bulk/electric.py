"""Standing electric records on the repeated paired register."""

from math import factorial

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from ..reader import taps


def survey(length, cost, singles=3, flat=1, inclined=1):
    """Return a single and three opposite-pair bills. Sum the longitudinal modes."""
    if length < 4 or length % 2 or min(singles, flat, inclined) <= 0:
        raise ValueError("Use an even period and positive path counts")
    m = np.arange(length//2+1)
    weights = np.full(len(m), 2.)
    weights[[0, -1]] = 1.
    r = 2*np.pi*m/length
    total = np.zeros(4)
    for start in range(0, len(m), 64):
        active = slice(start, start+64)
        q = r[active, None]
        # The symbol at fixed q,r is A - B cos(p-(q+r)/2).
        low = 4*singles*(np.sin(q/2)**2+np.sin(r/2)**2)
        for t in (q+r, q-r):
            low += 4*flat*np.sin(t/2)**2+8*inclined*np.sin(t/4)**2
        b = 8*inclined*np.cos(q/2)*np.cos(r/2)
        if start == 0:
            low[0, 0] = 1.
        denom = np.sqrt(low*(low+2*b))
        ratio = b/(low+b+denom)
        tail = ratio**length*np.where((m[active, None]+m) % 2, -1, 1)
        means = (1+tail)/((1-tail)*denom)
        if start == 0:
            means[0, 0] = (length**2-1)/(48*length*inclined)
        # Reflection average of cos(p) at fixed |q|,|r|. Remove the origin
        # from the mean of one as well as the mean of the inverse symbol.
        axial = ((low+b)*means-1)/(8*inclined)
        if start == 0:
            axial[0, 0] = means[0, 0]-(1-1/length)/(8*inclined)
        single = means*(1-np.cos(q))
        both = means*(1-np.cos(q)*np.cos(r))
        for i, reading in enumerate((means, 2*single, 2*both, 2*(means-axial))):
            total[i] += float(weights[active] @ reading @ weights)
    return (cost*total/length**2).tolist()


def direct(pattern, length):
    """Solve the grounded network instead of using translation modes."""
    if length < 4:
        raise ValueError("Overlapping steps")
    n = length**3
    sites = np.indices((length,)*3).reshape(3, -1).T
    edges = [np.ravel_multi_index(((sites+d) % length).T, (length,)*3)
             for d in pattern.directions]
    weights = np.repeat(pattern.paths, n)
    walk = coo_matrix((weights, (np.tile(np.arange(n), len(edges)), np.ravel(edges))),
                      shape=(n, n)).tocsr()
    lap = -walk
    lap.setdiag(pattern.paths.sum())
    source = np.full(n, -1./n)
    source[0] += 1
    potential = np.r_[0., spsolve(lap[1:, 1:], source[1:])]
    np.testing.assert_allclose(lap @ potential, source, atol=1e-12, rtol=0)
    # Each parallel route has this voltage drop in unit conductance coordinates.
    outgoing = potential[None, :]-potential[np.array(edges)]
    single = pattern.cost*float(pattern.paths @ np.sum(outgoing**2, axis=1))/2
    meter = np.sqrt(pattern.cost*pattern.paths[:, None]/2)*outgoing
    flags = taps(coo_matrix(meter.reshape(-1, 1)), np.ones(1))
    # Compare one positive at every relative booking, including coincidence.
    field = potential.reshape((length,)*3)
    pair = []
    for shift in sites:
        difference = potential-np.roll(field, shift, axis=(0, 1, 2)).ravel()
        pair.append(pattern.cost*float(difference @ (lap @ difference)))
    return dict(single=single, flags=flags, pair_mean=float(np.mean(pair)), near=pair[1],
                coincident=pair[0], far=pair[n//2], both=pair[length+1], axial=pair[length**2])


def series(x, offset):
    """cos(x) for offset zero or sin(x)/x for one, including x=0."""
    y = -x*x
    v = 1/factorial(32+offset)
    for k in range(30, -1, -2):
        v = v*y+1/factorial(k+offset)
    return v


def integrand(x, y):
    """After symmetry reduction q=πx, r=πxy. The Jacobian cancels the pole."""
    u = np.pi*x
    h = 0.
    for coefficient, t in ((6., 1.), (6., y), (2., 1+y), (2., 1-y),
                           (4., (1+y)/2), (4., (1-y)/2)):
        h = h+coefficient*(np.pi*t)**2/2*series(u*t/2, 1)**2
    high = x*x*h+16*series(u/2, 0)*series(u*y/2, 0)
    return 2/np.sqrt(h*high)


def limit(cost, divisions=2048):
    """Composite tensor Simpson rule with conservative fourth derivative bound."""
    if divisions < 2 or divisions % 2:
        raise ValueError("Need an even subdivision")
    grid = np.arange(divisions+1)/divisions
    weights = np.full(len(grid), 2.)
    weights[1::2] = 4.
    weights[[0, -1]] = 1.
    result = 0.
    for i in range(0, len(grid), 64):
        section = slice(i, i+64)
        result += float(weights[section] @ integrand(grid[section, None], grid) @ weights)
    value = result*cost/(3*divisions)**2
    margin = cost*(2*2e7/(180*divisions**4)+1e-10)
    return dict(price=value, interval=[value-margin, value+margin])
