"""A conditional optical clock from electric increments on the settled records."""
import json
from math import log, pi

import numpy as np
from scipy.linalg import solve
from numpy.polynomial import Polynomial

from .latency import packet
from .phase_records import HERE, BOOKINGS, name

LOW, HIGH = -.05, 4.
TRIAL = log(11/9)/13


def products(key, short=False, swap=False, home=None):
    info, tape, _, j, o, c, z, B = packet(key)
    t = min(len(j)-1, 23) if short else len(j)-1
    # A home uses its own edges and their incident loops.
    if home is not None:
        keep = np.flatnonzero(np.sum(abs(B[:, info['faces'][home]]) > 0, axis=1) == 2)
        if len(keep) != 3:
            raise ValueError("home edges")
        j, o, c, B = j[:, keep], o[:, keep], c[:, keep], B[keep]
    weight, test = c[:t], o[1:t+1]
    if swap:
        weight, test = test, weight
    L = np.tri(t)
    D = np.eye(t)-np.eye(t, k=-1)
    u = L.T @ solve(np.eye(t)+.25*L@L.T, weight-L@j[:t], assume_a='pos')
    v = u @ B
    a = np.sum(u*(D@test-j[:t]), axis=1)
    b = -np.sum(v*z[:t], axis=1)
    V = 3*(u@u.T)*(D@D.T)
    U = (39/25)*np.sum(v**2, axis=1)
    return a, b, V, U


def combine(values):
    n = max(len(r[0]) for r in values)
    a, b, V, U = np.zeros(n), np.zeros(n), np.zeros((n,n)), np.zeros(n)
    for x, y, v, u in values:
        k = len(x)
        a[:k] += x
        b[:k] += y
        V[:k, :k] += v
        U[:k] += u
    return a, b, V, U


def project(data):
    a, b, V, U = data
    M = np.array([np.ones(len(a)), np.linspace(0, 1, len(a))])
    return M@a, M*b, M@V@M.T, M*np.sqrt(U)


def profile(projections, g):
    """Point check over k, including k = 0 and its infinite limit."""
    a, b0, V, u = projections
    f = np.exp(-g*np.arange(b0.shape[1]))
    b = b0 @ f
    U = (u*f) @ (u*f).T
    y, z = (Polynomial([x, -w]) for x, w in zip(a, b, strict=True))
    x, c, d = (Polynomial([V[i,j], 0, U[i,j]]) for i,j in [(0,0), (0,1), (1,1)])
    n, den = d*y*y+x*z*z-2*c*y*z, x*d-c*c
    roots = (n.deriv()*den-n*den.deriv()).roots()
    ks = [0.] + [float(r.real) for r in roots if r.real > 0 and abs(r.imag) < 1.e-6]
    def statistic(k):
        residual = a-k*b
        return float(residual @ np.linalg.solve(V+k*k*U, residual))
    costs = [statistic(k) for k in ks] + [float(b @ np.linalg.solve(U,b))]
    winner = int(np.argmin(costs))
    return dict(gamma=g, initial=(ks+[None])[winner], chi2=costs[winner],
                upper_p=float(np.exp(-costs[winner]/2)), nominal=statistic(1/3))


def positive(coeff, depth=12):
    """Sufficient test on [0,1] by midpoint subdivision of Bernstein coefficients."""
    if min(coeff) > 1.e-10:
        return True
    if not depth or min(coeff[0], coeff[-1]) <= 1.e-10:
        return False
    rows = [coeff]
    while len(rows[-1]) > 1:
        rows.append(.5*(rows[-1][1:]+rows[-1][:-1]))
    return (positive(np.array([r[0] for r in rows]), depth-1)
            and positive(np.array([r[-1] for r in rows[::-1]]), depth-1))


def reject(p, low, high, critical):
    """Prove all gains fail in a rate interval. A false return keeps the interval."""
    a, B, V, F = p
    t = np.arange(B.shape[1])
    upper = np.exp(-low*t)
    lower = np.exp(-high*t)
    # Freeze the largest covariance. Bound displacement of the b vector
    # measured in the metric of the upper covariance for every k.
    U = (F*upper) @ (F*upper).T
    b = B @ (.5*(upper+lower))
    W = np.linalg.inv(np.linalg.cholesky(U))
    radius = np.linalg.norm(abs(W@B) @ (.5*(upper-lower)))
    c = (np.sqrt(critical)+radius+1.e-8)**2
    # Prewhiten by V and scale the gain to condition the quartic.
    H = np.linalg.inv(np.linalg.cholesky(V))
    x, y, R = H@a, H@b, H@U@H.T
    scale = np.sqrt(np.trace(R))
    y, R = y/scale, R/scale**2
    D = np.array([[R[1,1], -R[0,1]], [-R[1,0], R[0,0]]])
    coeff = np.array([x@x-c, -2*(x@y), y@y+x@D@x-c*R.trace(),
                      -2*(x@D@y), y@D@y-c*np.linalg.det(R)])
    if not np.isfinite(coeff).all():
        raise ArithmeticError('nonfinite coefficient')
    return positive(coeff/[1,4,6,4,1])


def outer(p, alpha=.05, resolution=.000025):
    # Coarse cells far from zero limit the cost of retaining unresolved tails.
    pending = [(LOW, 0.), (0., HIGH)]
    inside = []
    while pending:
        lo, hi = pending.pop()
        if reject(p, lo, hi, -2*log(alpha)):
            continue
        if hi-lo <= max(resolution, min(abs(lo), abs(hi))/100):
            inside.append([lo,hi])
        else:
            mid = (lo+hi)/2
            pending.extend([(lo,mid), (mid,hi)])
    result = []
    for a, b in sorted(inside):
        if result and result[-1][1] == a:
            result[-1][1] = b
        else:
            result.append([a,b])
    return result


def report():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    rates = dict(steady=0., trial=TRIAL, reverse=-TRIAL, direct=2*pi*theta/log(3),
                 slow=.0001, repeated=log(20/19)/143)
    output = {}
    for level in [1, 2]:
        keys = [name(l, seed) for l, seed in BOOKINGS if l == level]
        all_rows = {key:products(key) for key in keys}
        cases = {'all': list(all_rows.values())}
        if level == 2:
            cases.update(through24=[products(k, short=True) for k in keys],
                         home=[products(k, home=0) for k in keys],
                         swapped=[products(k, swap=True) for k in keys],
                         omit_longest=[all_rows[k] for k in keys[1:]])
            cases.update({k: [r] for k,r in all_rows.items()})
        for label, data in cases.items():
            p = project(combine(data))
            output[label if label in keys else f'L{level}-{label}'] = dict(periods=sum(len(r[0]) for r in data),
                    control={k:profile(p, g) for k,g in rates.items()}, outer=outer(p))
    return output


if __name__ == '__main__':
    doc = report()
    (HERE/'phase_optical.json').write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n')
    for k,v in doc.items():
        print(k, v['outer'], [round(t['chi2'], 4) for t in v['control'].values()])
