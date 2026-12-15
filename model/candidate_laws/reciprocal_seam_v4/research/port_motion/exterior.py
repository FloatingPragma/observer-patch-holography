"""An exterior colour reads the recombined far contact on separate preparations."""

from math import comb, log, sqrt

import numpy as np
from scipy.linalg import expm

from ..balanced_tip import charge, plan
from . import meters, predict


def distribution(background, extra):
    """Average over at most one addition. Its mixed marginals cannot form a second pair."""
    matrix = background+extra
    both = (np.linalg.det(matrix)-np.linalg.det(extra)).real
    one = np.trace(matrix).real-2*both
    p = np.array([1-one-both, one, both])
    if p.min() < -1e-10:
        raise ValueError("Invalid pair probabilities")
    return p


def rates(op, blank, full, side, v):
    u = expm((-1j*predict.PROBE_COUNT)*op)
    # Bring each final home and tip mode v to the measured port.
    read = np.kron(np.eye(2), v.conj()) @ u[48:]
    base = read @ blank @ read.conj().T
    w = np.array([distribution(base, read @ (a-blank) @ read.conj().T) for a in (blank, full)])
    # The outward field on the last cut is fixed for each total by the tree.
    phases = [charge.phase(0, (2*side-1)*3*n) for n in range(3)]
    return w @ charge.fringes(phases)


def reading(k, trials=meters.TRIALS):
    # Six output pairs, one reference pair. No seat counts enter the slope.
    n, m = trials, plan.ORDER
    w = np.array(plan.weights())
    value = float(2*(k[1]-k[0]) @ w/n)
    rem = plan.LIMIT**(2*m+1)/((2*m+1)*comb(2*m, m))
    error = 2*sqrt(log(2*7/.01)*float(w @ w)/n)+2*rem+1e-8
    return value-error, value+error


def reference(rng):
    k = rng.binomial(meters.TRIALS, charge.fringes([charge.phase(0, f) for f in (0, 1)]))
    return dict(counts=k.tolist(), unit=reading(k))


def sample(rng, unit, op, blank, full, side, v, far):
    k = rng.binomial(meters.TRIALS, rates(op, blank, full, side, v))
    total = charge.divide(reading(k), unit)
    return dict(counts=k.tolist(), total=total, per_excess=charge.divide(total, far))
