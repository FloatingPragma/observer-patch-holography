"""Check finite-window dynamics on the actual lifted links near and far from a veto."""

from collections import defaultdict
from math import factorial

import numpy as np

from ..dipole.return_path import GRAPH, LENGTH, step
from . import axes, motion, window

ZERO = (0,)*6
START = (window.START, ZERO)
EDGES = {a: [(b, tuple(map(int, d*axes.LIFT[k]))) for b in sorted(GRAPH[a])
             for k, d in [step(a, b)]] for a in range(12)}
TAU = .25
ORDER = 10
CENTER = 5*motion.RATE+1.5*motion.DRESS


def add(x, y):
    return tuple(a+b for a, b in zip(x, y, strict=True))


def neighbours(site, radius):
    a, key = site
    for b, direction in EDGES[a]:
        target = add(key, direction)
        if window.inside(target, radius):
            yield (b, target)


def approach(radius):
    """Use a repeated oriented face. Stop at the first prohibited move."""
    a, b, c = axes.TRIANGLES[0]
    tail = axes.PATHS[window.START, a][0]
    site = START
    for j in range(100):
        nxt = tail[j+1] if j < len(tail)-1 else (b, c, a)[(j-len(tail)+1) % 3]
        allowed = dict(neighbours(site, radius))
        if nxt not in allowed:
            return site, j
        site = nxt, allowed[nxt]
    raise ArithmeticError("No wall reached")


def pulse(initial, radius, fixed_degree):
    """Expand a charged comparison directly on neighbouring counter and port records."""
    term = {initial: 1.+0j}
    total = defaultdict(complex, term)
    for m in range(1, ORDER+1):
        next_term = defaultdict(complex)
        for site, value in term.items():
            nearby = list(neighbours(site, radius))
            diagonal = (5 if fixed_degree else len(nearby))*motion.RATE
            diagonal += motion.DRESS*LENGTH[window.START, site[0]]
            scale = (-1j*TAU/m)*value
            next_term[site] += scale*(diagonal-CENTER)
            for target in nearby:
                next_term[target] -= motion.RATE*scale
        for site, value in next_term.items():
            total[site] += value
        term = next_term
    bound = (CENTER*TAU)**(ORDER+1)/factorial(ORDER+1)
    if abs(sum(abs(v)**2 for v in total.values())-1) > 2*bound+bound**2+1e-10:
        raise ArithmeticError("Truncation")
    return total[initial]*np.exp(-1j*TAU*CENTER), bound, len(total)


def read(radius, near):
    site, steps = approach(radius) if near else (START, 0)
    reports = []
    for fixed in (False, True):
        value, bound, size = pulse(site, radius, fixed)
        rng = np.random.default_rng([2026120113, 75, int(radius*2), int(near), int(fixed)])
        signs = np.array([value.real, value.imag])
        sampled = 2*rng.binomial(motion.N, (1+signs)/2)/motion.N-1
        radius_sign = np.sqrt(2*np.log(2/motion.RISK)/motion.N)+bound+1e-10
        if np.max(abs(sampled-signs)) > radius_sign:
            raise ArithmeticError("Missed signed return")
        reports.append(dict(diagonal=fixed, nodes=size, prediction=signs.tolist(),
                            sampled=sampled.tolist(), error=float(radius_sign)))
    return dict(bound=radius, steps=steps, port=site[0], key=site[1],
                degree=len(list(neighbours(site, radius))), reports=reports)


def bottom(radius):
    """Bounds at any size. The degree rule matters at a blocked edge."""
    spectrum, w = motion.minimum()
    g = motion.RATE
    change = np.sqrt(3)*axes.PHI
    chain = 3*(int(np.floor(2*radius/change))+1)
    gap = (5/2)*g*(min(w)/max(w))**2*(2-2*np.cos(np.pi/(chain+1)))
    d = motion.DRESS
    # Match each port at the reference to one neighbour, on any nontrivial component.
    minimum = (2*g+d-np.hypot(2*g, d))/2
    return dict(length=chain, fixed=float(spectrum[0]+gap), live=float(minimum))


if __name__ == "__main__":
    for r in (13, 6.5):
        print(bottom(r))
        for wall in (False, True):
            print(read(r, wall), flush=True)
