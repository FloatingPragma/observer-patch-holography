"""Infer a velocity tensor without inserting a size or direction for the impulse."""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse.linalg import expm_multiply


TIMES = (0, 1, 8)


def columns(h, basis, delivered, x):
    """Mean inverse price squared and the two readings of one-count velocity."""
    price, rotate = np.linalg.eigh(basis.conj().T @ (h @ basis))
    u = basis @ rotate
    inputs = u.conj().T @ delivered
    inputs /= np.linalg.norm(inputs, axis=0)
    z = np.hstack([np.exp(-1j*t*price[:, None])*inputs for t in TIMES])
    inverse = (abs(z)**2/price[:, None]**2).sum(axis=0)
    start = u @ z
    late = u @ (np.exp(-1j*price[:, None])*z)
    point = x.repeat(2, axis=0)
    complete, band = [], []
    for axis in point.T:
        mark = axis[:, None]
        step = expm_multiply(1j*h, mark*late)-mark*start
        complete.append(step)
        band.append(basis.conj().T @ step)
    return inverse, np.array(complete), np.array(band)


def observations(inverse, steps):
    second = np.einsum("aij,bij->jab", steps.conj(), steps).real
    return np.column_stack((second[:, 0, 0], second[:, 1, 1], second[:, 2, 2],
                            2*second[:, 0, 1], 2*second[:, 0, 2], 2*second[:, 1, 2],
                            inverse))


def metric(v):
    a, b, c, d, e, f = v[:6]
    return np.array([[a, d, e], [d, b, f], [e, f, c]])


def certificate(a, dual):
    """Round a separating combination and verify its two positive coefficients."""
    weight = 10**12
    scale = 10**14
    y = np.rint(dual*weight).astype(np.int64)
    if sum(y) > 0:
        y = -y
    # Move the homogeneous dual vector into the strict positive cone.
    y[6] += weight//100000
    rounded = np.rint(a*scale).astype(np.int64)
    z = y.astype(object) @ rounded.astype(object)
    norm = sum(abs(int(t)) for t in y)
    # Allow 1e-12 per entry beyond rounding. Multiply the dual metric by two.
    pad = (scale//10**12+1)*norm
    x, b, c, d, e, f, inverse = z
    x, b, c = [2*v-6*pad for v in (x, b, c)]
    det = x*b*c+2*d*e*f-x*f*f-b*e*e-c*d*d
    if not (x > 0 and x*b > d*d and det > 0 and inverse > pad and sum(y) < 0):
        raise ValueError("Check separating combination")
    return dict(weights=y.tolist(), lower=-int(sum(y))/norm)


def release_fit(a):
    unit = np.ones(len(a))
    direct = np.linalg.solve(a[:7], unit[:7])
    prediction = a @ direct-unit
    return dict(release=direct.tolist(), axes=np.linalg.eigvalsh(metric(direct)).tolist(),
                error=abs(prediction).reshape(3, -1).max(axis=1).tolist())


def drift(a):
    """Test stationarity of the speed square with no use of price or mass."""
    starts = a[:7, :6]
    changes = a[7:, :6]-np.tile(starts, (2, 1))
    # Check an approximate left inverse of the 14 changes with integer products.
    s, t = 10**14, 10**8
    witness = np.rint(t*np.linalg.pinv(changes)).astype(np.int64).astype(object)
    rows = np.rint(s*a[:, :6]).astype(np.int64).astype(object)
    diff = rows[7:]-np.tile(rows[:7], (2, 1))

    def norm(m):
        return int(abs(m).sum(axis=1).max())

    width = s//10**12+1
    residual = norm(s*t*np.eye(6, dtype=object)-witness @ diff)+12*width*norm(witness)
    if residual >= s*t:
        raise ValueError("A constant speed square has not been excluded")
    # Any nonzero choice of metric must change at least one speed square.
    lower = (s*t-residual)/(norm(witness)*(norm(rows[:7])+6*width))
    return dict(relative=lower, residual=residual/(s*t), witness=witness.tolist())


def fit(a):
    unit = np.ones(len(a))
    scale = np.linalg.norm(a, axis=0)
    matrix = a/scale
    envelope = np.column_stack((np.vstack([matrix, -matrix]), -np.ones(2*len(a))))
    attempt = linprog(np.r_[np.zeros(7), 1.], A_ub=envelope, b_ub=np.r_[unit, -unit],
                      bounds=(None, None), method="highs")
    if not attempt.success:
        raise ValueError("Check simultaneous fit")
    v = attempt.x[:7]/scale
    left, right = np.split(attempt.ineqlin.marginals, 2)
    witness = certificate(a, left-right)
    # A positive scalar shift repairs an indefinite proposal for an upper bound.
    admissible = v.copy()
    admissible[:3] += max(0., 1e-6-np.linalg.eigvalsh(metric(v))[0])
    admissible[-1] = max(v[-1], 1e-10)
    predicted = a @ admissible
    admissible *= 2/(min(predicted)+max(predicted))
    if min(np.linalg.eigvalsh(metric(admissible))) <= 0 or admissible[-1] <= 0:
        raise ValueError("No feasible comparison")
    return dict(**release_fit(a), drift=drift(a),
                certificate=witness, positive=admissible.tolist(), rows=a.tolist(),
                upper=float(max(abs(a @ admissible-unit))))
