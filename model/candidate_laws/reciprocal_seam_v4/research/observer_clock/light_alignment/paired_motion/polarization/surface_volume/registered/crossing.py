"""Neutral geometry, selected contacts and charged wave quadratures."""

import numpy as np
from scipy.integrate import quad
from scipy.special import jv

from .... import survey
from ....bulk import repeat
from .. import reader
from ..matching import bands
from ...fixed_fork import fork

TIMES = (1., .75, 1.25)
RADII = (.4, 1/3, 1/3)
SHOTS = 2**52
RISK = 2e-6
PAD = np.sqrt(np.log(2/RISK)/(2*SHOTS))+2e-9


def faces(data, optical):
    coords = reader.addresses(data, optical)
    rows = {tuple(x): j for j, x in enumerate(coords)}
    edges = set(map(tuple, np.vstack((data.edges, data.edges[:, ::-1]))))
    pattern, _ = repeat.recover(data, optical)
    c = pattern.moment/2
    dual = np.linalg.inv(repeat.BASIS).T
    out = []
    for axis, step in enumerate(np.eye(3, dtype=int)):
        nearest = {}
        for i, x in enumerate(coords):
            j = rows.get(tuple(x+step))
            if j is None:
                continue
            key = "open" if (i, j) in edges else "cut"
            rank = (x @ x+coords[j] @ coords[j], data.reports[i], data.reports[j])
            if key not in nearest or rank < nearest[key]:
                nearest[key] = rank
        normal = dual[axis]/np.linalg.norm(dual[axis])
        # Every other face is farther than the front at the last stop.
        room = min(.5/np.linalg.norm(dual, axis=1))
        if c*(.5+RADII[axis]+TIMES[axis]) >= room:
            raise ValueError("The launch reaches a third booking")
        out.append(dict(normal=normal, speed=c,
                        **{k: np.array(v[1:]) for k, v in nearest.items()}))
    return out


def emulator(pattern):
    """Use the neutral 48-digit quadrature as a numerical value of the torus mean."""
    m = fork.supply.price(fork.partition())[1]
    free = bands.folded(pattern, 48, np.zeros(3))
    j = bands.Reduction(free, m).local(0.)[0][1]
    return np.array([m, m*m*j])/(1+(m*j)**2)


def overlap(x, a):
    """Normalized intersection of two equal balls of radius a."""
    y = abs(x)/(2*a)
    return 0. if y >= 1 else (1-y)**2*(1+y/2)


def signal(axis, terms):
    """Direct retarded Klein-Gordon kernel. Use neutral travel units."""
    a, t = RADII[axis], TIMES[axis]
    m = np.linalg.norm(terms)
    # Centre separation is one. Integrate the shells that hit both balls.
    lo, hi = 1-2*a, min(t, 1+2*a)

    def shell(r):
        return quad(lambda x: x*overlap(x, a), abs(1-r), 2*a, epsabs=1e-14)[0]

    def grad(r):
        return (r-1)*overlap(r-1, a)

    def integral(func, order):
        def kernel(r):
            z = m*np.sqrt(max(0., t*t-r*r))
            ratio = jv(order, z)/z**order if z else (.5 if order == 1 else .125)
            return r*func(r)*ratio
        return quad(kernel, lo, hi, points=[1.], epsabs=1e-14)[0]

    f = shell(t)
    sine = f/2-m*m*integral(shell, 1)/4
    time = -grad(t)/2-m*m*(t*f/2-m*m*t*integral(shell, 2))/4
    normal = sine-grad(t)/2+m*m*integral(grad, 1)/4
    return np.array([time-1j*terms[0]*sine, time-1j*terms[1]*sine,
                     time+normal, time-normal])


def draw(rng, amplitude):
    """Reverse the analyser on separate releases. Difference two occupancy counts."""
    values = np.asarray(amplitude)
    if np.max(abs(values)) > 1:
        raise ValueError("Invalid contrast")
    return rng.binomial(SHOTS, (1+values[..., None]*np.array([1., -1.]))/2)


def contrast(counts):
    hits = np.asarray(counts)
    if hits.shape[-1] != 2 or not np.all((0 <= hits) & (hits <= SHOTS)):
        raise ValueError("Missing or out-of-range counts")
    return (hits[..., 0]-hits[..., 1])/SHOTS
