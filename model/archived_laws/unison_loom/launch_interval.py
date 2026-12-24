"""A matched first interval from two electric copies and the next loop. See CHARGE_CLOCK.md."""
from typing import NamedTuple

import numpy as np

from . import drift_test, reader


class Field(NamedTuple):
    impulse: float
    power: float
    phi: np.ndarray
    current: np.ndarray
    force: np.ndarray
    filter: np.ndarray
    observed: np.ndarray


def instrument(info, contrasts, transfers, close, opening, following):
    """The predictor sees only opening differences and the transactions of write one."""
    C, mesh, z, U, E = drift_test.initial(info, contrasts)
    # E uses the reference kick. Extract the unit response independently of that gain.
    _, gradient = reader.loops_and_gradient(mesh, U)
    g = gradient[:, :3, :3].trace(axis1=1, axis2=2).imag
    expected = E[:, :3, :3].trace(axis1=1, axis2=2).imag
    if not np.allclose(expected, transfers-reader.H*g, atol=1e-10, rtol=0):
        raise ValueError("first impulses disagree")
    model = drift_test.trace_curve(mesh, U, E, np.array([reader.H]))[0][0]
    y = following[:, 2]+1j*following[:, 3]
    return Field(float(g @ (transfers-(close+opening)/2)), float(g @ g),
                 z @ C, transfers @ C, g @ C, model, y)


def pool(fields):
    values = list(zip(*fields, strict=True))
    return Field(sum(values[0]), sum(values[1]), *map(np.concatenate, values[2:]))


def calibration(f):
    return f.impulse/f.power, np.sqrt(1.5/f.power)


def statistic(f, b, d):
    centre, se = calibration(f)
    phase = f.phi+d*(f.current-b*f.force)
    rot = np.exp(.5j*phase)
    direction = (rot*f.filter).imag
    v = np.linalg.norm(direction)
    z = 0. if v < 1e-12 else direction @ (rot*f.observed).imag/(np.sqrt(3)*v)
    return ((b-centre)/se)**2+z*z


def bounds(f, boxes):
    """Lower and upper score limits on boxes with columns b_min, b_max, d_min, d_max."""
    b0, b1, d0, d1 = boxes.T
    centre, se = calibration(f)
    distance = abs((b0+b1)/2-centre)
    low = np.maximum(0., distance-(b1-b0)/2)**2/se**2
    high = (distance+(b1-b0)/2)**2/se**2
    phase = f.phi+np.outer((d0+d1)/2, f.current)-np.outer((b0*d0+b1*d1)/2, f.force)
    width = np.outer((d1-d0)/2, abs(f.current))+np.outer((b1*d1-b0*d0)/2, abs(f.force))
    r = np.exp(.5j*phase)
    a = (r*f.filter).imag
    n = abs((a*(r*f.observed).imag).sum(1))
    v = np.linalg.norm(a, axis=1)
    # Both products in the numerator share a phase. Only the sum angle moves.
    # Linearize the sum before taking absolute values. The absolute second
    # derivative of one summand in the full phase is bounded by |filter*y|/2.
    product = f.filter*f.observed
    slope = (r*r*product).imag/2
    dn = (abs(slope @ f.current)*(d1-d0)/2+abs(slope @ f.force)*(b1*d1-b0*d0)/2
          + (width*width) @ abs(product)/4)
    dn = np.minimum(dn, width @ abs(product)/2)
    dv = np.linalg.norm(width*abs(f.filter)/2, axis=1)
    below = np.maximum(0., n-dn)/(v+dv+1e-12)
    below[v-dv <= 1e-12] = 0.
    above = np.full_like(v, np.inf)
    np.divide(n+dn, v-dv, out=above, where=v-dv>1e-12)
    return low+below**2/3-1e-8, high+above**2/3+1e-8


def subdivide(boxes):
    b0, b1, d0, d1 = boxes.T
    mid, half = (b0+b1)/2, (d0+d1)/2
    return np.vstack([np.column_stack([a, b, c, d])
                      for a, b in ((b0, mid), (mid, b1))
                      for c, d in ((d0, half), (half, d1))])


def cover(f, alpha, ceiling=8., depth=8):
    """Retain the entire continuous acceptance set, including unresolved boxes."""
    centre, se = calibration(f)
    cut = -2*np.log(alpha)
    radius = se*np.sqrt(cut)+1e-9
    b0, b1 = max(0., centre-radius), centre+radius
    if b1 <= 0:
        return np.empty((0, 4))
    knots = np.linspace(0., ceiling, 129)
    active = np.column_stack([np.full(128, b0), np.full(128, b1), knots[:-1], knots[1:]])
    retained = []
    for step in range(depth+1):
        uncertain = []
        for start in range(0, len(active), 256):
            row = active[start:start+256]
            lower, upper = bounds(f, row)
            if step == depth:
                retained.append(row[lower <= cut])
            else:
                retained.append(row[upper <= cut])
                uncertain.append(row[(lower <= cut) & (upper > cut)])
        if not uncertain:
            break
        active = subdivide(np.vstack(uncertain))
        if not len(active):
            break
    return np.vstack(retained)


def ranges(f, alpha, ceiling=8., depth=8):
    centre, se = calibration(f)
    boxes = cover(f, alpha, ceiling, depth)
    if not len(boxes):
        return None
    b0, b1, d0, d1 = boxes.T
    def span(a, b):
        return [float(min(a)), float(max(b))]
    return dict(estimate=centre, se=float(se), rings=len(f.phi), b=span(b0, b1), d=span(d0, d1),
                period=span(np.sqrt(b0*d0), np.sqrt(b1*d1)),
                reference=float(statistic(f, 1/3, 1/3)))
