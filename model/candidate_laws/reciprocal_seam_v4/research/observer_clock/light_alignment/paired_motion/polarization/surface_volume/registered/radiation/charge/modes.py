"""Check both field polarizations and bound the cost with all local swaps active."""

import numpy as np
from flint import arb, ctx

from . import isolate
from ..........dynamics import RATE
from .transport import CHI

WEIGHT = 6


def step(u, v):
    """One horizontal kick and two half steps on the loops between copies."""
    b, d = 1-v/8, 1-v/4
    return d-b*(u+v/2), b, -v/2-d*(u+v/2), d


def quadratic(u, v):
    """Symmetric quadratic form that generates the one-write rotation."""
    a, b, c, d = step(u, v)
    omega = np.arccos((a+d)/2)
    if np.any((omega <= 0) | (omega >= np.pi)):
        raise ValueError("Handle static or unstable modes separately")
    scale = CHI*omega/((u+v)*np.sin(omega))
    return omega, -c*scale, (a-d)*scale/2, b*scale


def spectrum(x, y, z):
    """Squared frequencies before time discretization on a regular product."""
    g = 4*(np.sin(x/2)**2+np.sin(y/2)**2+np.sin((x-y)/2)**2)
    delta = 4*np.sin(z/2)**2
    plus = 3+np.sqrt(np.maximum(0, 9-g))
    return g, delta, g/plus, plus


def trial(n):
    """Numerical vacuum trial for comparison with the analytic upper bound."""
    k = (np.arange(n)+.5)*2*np.pi/n
    along, normal = [], []
    for z in k:
        g, delta, low, high = spectrum(k, k[:, None], z)
        omega, price, _, _ = quadratic(g/9, WEIGHT*delta/9)
        h = 9*price/omega
        vertical = 0.
        for value in (low, high):
            omega, price, _, _ = quadratic(0, WEIGHT*(value+delta)/9)
            number = 9*price/omega
            h += number*delta/(value+delta)
            vertical += number*value/(value+delta)
        along.append(h.mean()/3)
        normal.append(vertical.mean()/2)
    x, y = np.mean(along), np.mean(normal)
    static = float(isolate.homogeneous()[1])
    return x, y, static+RATE*(3*(-np.expm1(-x/2))+2*(-np.expm1(-y/2)))


def bound():
    """No numerical Brillouin sum enters these inequalities."""
    with ctx.workprec(128):
        cost = isolate.homogeneous()[1]
        green = cost*12
        if not green < arb(1)/3:
            raise ValueError("Check the uniform electrostatic integral")
        horizontal = (arb(18)/5*3*2*green).sqrt()
        mixed = 2*(arb(12)/7*3/2*green).sqrt()
        total = (horizontal+mixed)/12
        hop = arb.pi()/4
        speed2 = arb(2)/3
        return dict(static=cost, quanta=total, trial=cost+hop*total/2,
                    required=speed2/(2*hop))


if __name__ == "__main__":
    print(bound())
    for count in (16, 32, 64):
        print(count, trial(count))
