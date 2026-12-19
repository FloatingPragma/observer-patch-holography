"""Bound the likelihood of an extra triplet turn without a frequency ratio."""
import numpy as np

from .. import clock


def peak(offset, cross, age, depth=20):
    """Cover every doublet angle. The arrays give the probability of the observed bit."""
    radius = np.pi
    nodes = np.array([0])
    lower = -np.inf
    for _ in range(depth):
        radius /= 2
        nodes = (nodes[:, None]*2+np.arange(2)).ravel()
        bounds = []
        for start in range(0, len(nodes), 32):
            mid = (2*nodes[start:start+32]+1)*radius
            z = cross[:, None]*np.exp(-1j*age[:, None]*mid)
            p = offset[:, None]+z.real
            dp = age[:, None]*z.imag
            safe = p[:, np.all(p > 1.e-12, axis=0)]
            if safe.size:
                lower = max(lower, float(np.log(safe-1.e-12).sum(0).max()))
            pad = .5*radius**2*age**2*abs(cross)
            u = p+pad[:, None]+1.e-11
            bounds.append(np.log(u).sum(0)+radius*abs((dp/u).sum(0)))
        upper = np.concatenate(bounds)
        if not np.isfinite(upper).all() or upper.max() < lower:
            raise ArithmeticError('lost a likelihood maximum')
        if upper.max()-lower < .0001:
            break
        nodes = nodes[upper >= lower]
    if not np.isfinite(lower):
        raise ArithmeticError('no resolved phase')
    return np.array([lower, upper.max()])


def alternatives(data, x):
    """Give each age its own phase or permit an unknown rate common to all ages."""
    a = data['poly']@np.exp(-1j*x*np.arange(data['poly'].shape[1]))
    c = data['high']
    sign = np.where(data['plus'], 1., -1.)
    offset = .5+sign*(abs(a)**2+abs(c)**2-.5)
    cross = sign*2*a.conj()*c
    age = data['age']
    separate = np.zeros(2)
    for k in np.unique(age):
        ids = age == k
        separate += peak(offset[ids], cross[ids], np.ones(ids.sum()))
    shared = peak(offset, cross, age)
    nominal = clock.score(data, clock.LOW, clock.LOW*clock.RHO)
    return dict(by_age=(nominal-separate[::-1]).tolist(),
                common=(nominal-shared[::-1]).tolist())
