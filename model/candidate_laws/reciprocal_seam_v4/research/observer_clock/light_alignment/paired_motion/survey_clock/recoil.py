"""One-count records bound the whole price response to a phase gradient."""

from math import asin, log, sqrt, tan

import numpy as np

from . import read, walk


def band(count):
    """Invert the two-sided Bernoulli Bernstein bound, retaining the zero count."""
    h = count/read.N
    a = log(2/read.RISK)/read.N
    c = 2*a/3
    lo = max(h-c, 0.)
    hi = h+c
    return [lo+a-sqrt(a*a+2*a*lo), min(1., hi+a+sqrt(a*a+2*a*hi))]


def axis(model, v, points, estimates, rng):
    # Centre by a rounded pilot. Its value has no bearing on the identity.
    centre = round(float(abs(v)**2 @ points))
    x = points-centre
    size = float(np.max(abs(x)))
    scaled = x/size
    column = scaled*v
    active = walk.norm(column)
    fired = float(np.vdot(column, model.matrix @ column).real)
    # Neutral reference uses the same profile of allowed directions on a uniform input.
    u = np.zeros_like(v)
    n = len(u)//2
    u[:n] = scaled[:n]/sqrt(n)
    neutral = float(np.vdot(u, model.model.operator() @ u).real/model.limit)
    both, only, refused = rng.multinomial(read.N, [fired, active-fired, 1-active])
    blank = int(rng.binomial(read.N, neutral))
    l, h = band(both+only)
    p = band(both)[1]
    b = band(blank)[0]
    if not b > 0 or not 0 < p < l/2:
        raise ValueError("Unresolved neutral reference or charged mask")
    low, high = estimates
    bound = 2*h*max(0., asin(sqrt(p/l))-low)*tan(high)/b
    return dict(centre=centre, scale=size, variance=active*size**2, reference=neutral*size**2,
                mask=fired/active, counts=[int(both), int(only), int(refused), blank],
                upper=bound)


def compare(model, data, v, estimates, rng):
    row = float(np.max(abs(model.matrix) @ np.ones(len(v))))
    if row >= .5:
        raise ValueError("The spectral angle may leave the concave range")
    axes = [axis(model, v, np.tile(x, 2), estimates, rng) for x in data.positions.T]
    return dict(row=row, axes=axes)
