"""Return the delivered modes to the same pair of collection trees before comparison."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from . import apparatus, counts, guide, motion


def occupation(filled, case, blank):
    """Undo the wait by two checkerboard signs and another forward exposure."""
    first = motion.disturb(filled, case)[int(not blank)]
    u = expm(-26j*guide.graph())
    after = guide.apply(first, u)
    j = np.arange(guide.WIDTH)
    phase = (-1j)**((j*j+j//3) % 4)
    back = phase[:, None]*(guide.GAMMA @ u @ guide.GAMMA)
    rho = guide.apply(after, back)
    return apparatus.mode(rho, guide.port(int(case == "remove")))


def route(bits, *, graded, repeat):
    """Swap through a buffer. Repeating the route removes the transposition."""
    x = list(bits)
    phase = 1
    for i, j in [(0, 2), (0, 1), (1, 2)]*(1+int(repeat)):
        if graded:
            phase *= (-1)**(x[i]*x[j]+(x[i]+x[j])*sum(x[i+1:j]))
        x[i], x[j] = x[j], x[i]
    return tuple(x), phase


def fringe(p, buffer, *, graded, repeat):
    """Keep the other occupations, including the wrong ones."""
    z = 0.
    for i, j in product(range(2), repeat=2):
        bits = (i, j, buffer)
        out, sign = route(bits, graded=graded, repeat=repeat)
        weight = p**(i+j)*(1-p)**(2-i-j)
        z += weight*sign*(out == bits)
    return (1+z)/2


def sample(filled, case, rng):
    result = []
    for blank in (True, False):
        p = occupation(filled, case, blank)
        for graded, repeat in ((True, False), (False, False), (True, True)):
            q = fringe(p, int(case == "remove"), graded=graded, repeat=repeat)
            result.append(dict(blank=blank, graded=graded, repeat=repeat, plus=counts.draw(rng, q)))
    return result


def turns():
    """Two signed guide symmetries. The second crosses a cell boundary."""
    n = 2*guide.LENGTH
    shift = np.roll(np.eye(n), 2, axis=0)
    z = np.kron(np.eye(guide.LENGTH), guide.Z)
    zero = np.zeros_like(z)
    p = np.kron(np.eye(n), guide.X)
    j = np.block([[zero, -shift @ z], [z, zero]])
    return p, j, np.kron(np.eye(2), shift)
