"""How much surface weight leaves the entire low group at weak electric price?"""

from math import pi, prod, sqrt

import numpy as np
from scipy.linalg import eigh

from .. import plane, ring
from . import bands, two

LOG_SLOPE = 3/(4*sqrt(2)*pi**2)


def loss(shape):
    """Sum both directions of transfer for the same port, then average the ports."""
    if len(shape) != 3 or min(shape) < 1:
        raise ValueError("Check periodic owner counts")
    yz = np.array(np.meshgrid(*map(plane.phases, shape[1:]), indexing="ij")).reshape(2, -1).T
    terms = {}
    for x in plane.phases(shape[0]):
        k = np.column_stack((np.full(len(yz), x), yz))
        _, e, _, current = bands.inputs(k)
        j = current.reshape(len(k), 5, -1)
        gram = j @ bands.dagger(j)/4
        for label, proj, weight, omega in bands.projectors(k):
            norm = np.sum(gram*proj, axis=(1, 2)).real
            part = np.divide(norm*weight, (e+omega)**2, out=np.zeros_like(e), where=omega > 0)
            terms[label] = terms.get(label, 0.)+part.sum()/prod(shape)
    return terms


def group(q, limit, divisor, active):
    """Use complete spectral subspaces so a rotated or split doublet counts once."""
    h = two.operator(q, limit, divisor, active).matrix().toarray()
    count = 4 if q else 6
    energies, v = eigh(h, subset_by_index=[0, count])
    if not (energies[count-1]-energies[0] < .05 and energies[count]-energies[0] > 1):
        raise ArithmeticError("Unresolved low group")
    return v[:, :count]


def missing(divisor, limit=1, active=(True, True)):
    neutral = group(0, limit, divisor, active)
    hits = np.zeros(6)
    for q in (1, -1):
        charged = group(q, limit, divisor, active)
        for port in range(4):
            take = ring.add(8, 4, port) if q > 0 else ring.add(8, 3, port).T
            samples = (neutral.T.reshape(-1, take.shape[1]) @ take.T).reshape(6, -1).T
            hits += np.linalg.norm(charged.conj().T @ samples, axis=0)**2
    return (1-2*hits/4)*divisor/plane.KAPPA


if __name__ == "__main__":
    print("Depth two", loss((1, 1, 2)))
    for scale in (64, 128):
        print(scale, missing(scale), missing(scale, 2))
    print("Blank", missing(64, active=(False, False)))
    previous = None
    for side in (4, 8, 16, 32, 64):
        result = loss((side,)*3)
        current = sum(result.values())
        print(side, result, current, None if previous is None else
              (current-previous)/np.log(2), flush=True)
        previous = current
    print("Asymptotic slope", LOG_SLOPE)
