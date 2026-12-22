"""Compare the two time shifts with no contact calibration or parity quadrature."""

from math import factorial

import numpy as np

from .reader import Band


NODES = np.arange(-29, 30, 2)
CHECKS = np.arange(-13, 14, 2)
DENOM = np.array([np.prod(float(x)-NODES[NODES != x]) for x in NODES])


def compatible(reference, trial, error):
    """Cover h_trial / h_reference between zero and one on the short branch."""
    if (len(reference) != len(NODES) or len(trial) != len(NODES) or not 0 <= error <= 1
            or not all(0 <= p <= 1 for p in (*reference, *trial))):
        raise ValueError("Need both complete trains of flip counts")
    target = np.asarray(trial)[(CHECKS+29)//2]
    count = 64
    cells = np.arange(count)
    while True:
        z = (cells[:, None]+.5)*CHECKS/count
        delta = z[:, :, None]-NODES
        # The midpoints have odd numerator and even denominator. No node hits.
        prod = np.prod(delta, axis=2)
        basis = prod[:, :, None]/(delta*DENOM)
        fit = basis @ reference
        # If compatible, the norm sqrt(D) differs from its trial value by
        # at most a quarter per reference tick. Square only after this step.
        motion = abs(CHECKS)/(8*count)
        radius = (error*(1+abs(basis).sum(axis=2)) + 1e-11
                  + 2*.5**30*abs(prod)/float(factorial(30))
                  + motion*(2*np.sqrt(target+error)+motion))
        cells = cells[np.all(abs(fit-target) <= radius, axis=1)]
        if not len(cells):
            return ()
        if count >= 2**19 or len(cells) >= 1024:
            break
        cells = (2*cells[:, None]+np.array([0, 1])).ravel()
        count *= 2
    pieces = np.split(cells, np.nonzero(np.diff(cells)>1)[0]+1)
    return tuple(Band(int(p[0])/count, (int(p[-1])+1)/count) for p in pieces)


def align(launch, read, error):
    """Both possible orientations. A zero lower endpoint gives no finite inverse."""
    if launch.centre != read.centre:
        raise ValueError("Use the same central exposure")
    # Earlier emission and later detection both lengthen the exposure.
    x = (*reversed(launch.later), *launch.earlier)
    y = (*reversed(read.earlier), *read.later)
    return {"read_over_launch": compatible(x, y, error),
            "launch_over_read": compatible(y, x, error)}
