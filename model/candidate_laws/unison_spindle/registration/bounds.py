"""Simultaneous outer confidence bounds for a finite nonnegative response."""
import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtri

from .meters import LAGS

RISK = .001


def directions(gram):
    """Use only the guides. Include symmetric and antisymmetric contrasts."""
    eye = np.eye(len(LAGS))
    unit = eye[LAGS == 0]
    later = eye[LAGS > 0]
    earlier = eye[LAGS < 0][::-1]
    bank = [eye, later-earlier, unit-later, unit-earlier]
    if np.linalg.cond(gram) < 1.e8:
        objectives = np.array([np.ones_like(LAGS), LAGS, abs(LAGS),
                               LAGS.clip(0), (-LAGS).clip(0)])
        bank.append(np.linalg.solve(gram, objectives.T).T)
    return np.vstack(bank)


def projections(parts, displaced):
    x, y, gram, vx, vy = parts
    h = directions(gram)

    def sd(cov):
        return np.sqrt(np.maximum(0., np.einsum('ij,ij->i', h@cov, h)))

    z = -ndtri(RISK/(2*len(h)))
    return h@x[:, int(displaced)], h@y, z*sd(vx), z*sd(vy)


def constraints(data, start, stop):
    """Outer half spaces in probabilities and inverse gain. Use a secant of the SD."""
    m, F, a, b = data
    if np.isfinite(stop) and start < stop:
        left, right = np.hypot(start*a, b), np.hypot(stop*a, b)
        slope = (right-left)/(stop-start)
        intercept = left-start*slope
    else:
        slope, intercept = a, b
    A = np.vstack([np.column_stack([-F, m-slope]), np.column_stack([F, -m-slope])])
    rhs = np.tile(intercept, 2)
    scale = np.maximum(1., abs(A).max(axis=1))
    return A/scale[:, None], rhs/scale


class Empty(Exception):
    """A positive lower bound on the slack needed to fit the comparison."""


def solve(system, objective, cap):
    """Recheck the objective with a dual bound on a simplex times [0,cap]."""
    A, b = system
    mass = np.r_[np.ones(len(LAGS)), 0.]
    fit = linprog(objective, A_ub=A, b_ub=b, A_eq=mass[None, :], b_eq=[1.],
                  method='highs')
    if fit.status == 2:
        # A convex combination of rows must hold at any compatible reading.
        n = len(b)
        test = linprog(np.r_[objective*0, 1.], A_ub=np.c_[A, -np.ones(n)], b_ub=b,
                       A_eq=np.r_[mass, 0.][None, :], b_eq=[1.], method='highs')
        if test.success:
            w = np.maximum(0., -test.ineqlin.marginals)
            r = w@A
            if r[:-1].min()+min(0., r[-1])*cap-w@b > 1.e-7:
                raise Empty
    if not fit.success:
        raise ArithmeticError(fit.message)
    w = np.minimum(fit.ineqlin.marginals, 0.)
    r = objective-w@A
    lower = w@b+r[:-1].min()+min(0., r[-1])*cap
    if not np.isfinite(lower) or abs(lower-fit.fun) > 1.e-5:
        raise ArithmeticError('uncertain linear bound')
    return float(lower-1.e-7)


def point(data, index):
    """Cover every possible gain, including both limits. Drop certified gaps only."""
    m, F, a, b = data
    target = F[:, index]

    def excess(r):
        x = r*m-(1-r)*target
        err = np.hypot(r*a, (1-r)*b)
        return np.r_[x-err, -x-err]

    def keep(left, right, u, v, depth):
        # r=s/(1+s). Both signed excesses over the norm are concave.
        if ((u > 1.e-9) & (v > 1.e-9)).any():
            return False
        if depth == 0 or max(u) <= 0 or max(v) <= 0:
            return True
        mid = (left+right)/2
        w = excess(mid)
        return (keep(left, mid, u, w, depth-1)
                or keep(mid, right, w, v, depth-1))

    return keep(0., 1., excess(0.), excess(1.), 28)


def interval(parts, displaced=False):
    data = projections(parts, displaced)
    m, F, a, b = data
    eligible = abs(m) > a
    pure = [int(j) for i, j in enumerate(LAGS) if point(data, i)]
    nominal = abs(m-F[:, LAGS == int(displaced)].ravel()) <= np.hypot(a, b)
    result = dict(unit=bool(nominal.all()), pure=pure)
    if not eligible.any():
        return dict(**result, status='unbounded inverse gain', mean=[-6., 6.],
                    gain=[0., None], absolute=6.)
    # Every feasible s=1/g obeys s (|m|-a) <= max_j |F_j| + b.
    cap = float(((abs(F).max(axis=1)+b)[eligible]/(abs(m)-a)[eligible]).min())+1.e-7
    try:
        return dict(**result, **envelope(data, cap))
    except Empty:
        return dict(unit=False, pure=[], status='empty', mean=None,
                    gain=None, absolute=None)


def envelope(data, cap):
    lo, hi = 0., cap
    axis = np.r_[np.zeros(len(LAGS)), 1.]
    for _ in range(3):
        system = constraints(data, lo, hi)
        lo = max(0., solve(system, axis, cap))
        hi = min(cap, -solve(system, -axis, cap))
    mean = [max(-6., solve(system, np.r_[LAGS, 0.], cap)),
            min(6., -solve(system, np.r_[-LAGS, 0.], cap))]
    absolute = min(6., -solve(system, np.r_[-abs(LAGS), 0.], cap))
    return dict(status='bounded' if lo > 0 else 'unbounded gain',
                gain=[1/hi, 1/lo if lo else None], mean=mean, absolute=absolute)
