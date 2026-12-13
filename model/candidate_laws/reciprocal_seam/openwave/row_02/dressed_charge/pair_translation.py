"""What fraction of a two-word translation can be assigned to the electric supports?"""
from functools import cache
import json
from math import log, sin, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from . import pulse_recoil as pulse

arm = pulse.arm
TICKS, ORDER = 72, 22
SHOTS = pulse.SHOTS
CASES = pulse.CASES+[(.5, 1.)]  # final launch parks the electric term
# Six cases, two pitches, two quadratures, two terminal readings and two integrals.
EPS = sqrt(2*log(2*len(CASES)*2*2*4/.01)/SHOTS)+1e-10
RHO = sin(4.25/6)**2


def weights():
    """Correct the composite trapezoid on a uniform one-third clock."""
    # g(d) = asin(sqrt(d))*sqrt(1-d)/sqrt(d), F(d) = 1/g(d).
    g, f = [1.], [1.]
    for n in range(1, ORDER+1):
        g.append(-sum(g)/(2*n+1))
        f.append(-np.dot(g[1:], f[::-1]))
    kernel = np.array([f[-1]])
    for coefficient in f[-2::-1]:
        kernel = np.convolve(kernel, [-.25, .5, -.25])
        kernel[len(kernel)//2] += coefficient
    trapezoid = np.ones(TICKS+1)/3
    trapezoid[[0, -1]] /= 2
    return np.convolve(trapezoid, kernel)


W = weights()
RADIUS = np.linalg.norm(W)*EPS+TICKS/3*RHO**(ORDER+1)/(1-RHO)


def history(r, contact, parked):
    """Negative comparison times use the conjugate preparation and ordinary forward flight."""
    lower = pulse.packet(22, 44, np.pi/2, True)
    upper = pulse.packet(2, 18, np.pi/2+r)
    initial = lower[arm.L]*upper[arm.U]
    h = arm.generator(contact).copy()
    if parked:
        h.setdiag(h.diagonal()+(arm.L % 2)/12)

    def advance(v, n):
        return expm_multiply((-1j/3)*h, v, start=0, stop=n, num=n+1)

    early = advance(initial.conj(), ORDER)[1:][::-1].conj()
    return np.vstack((early, advance(initial, TICKS+ORDER)))


def swap(i, x):
    return np.where((x == i) | (x == i+1), 2*i+1-x, x)


def ports(states, step):
    """Three terminal tests per delay. The clipped translation has an orthogonal overflow."""
    if step not in (1, 2):
        raise ValueError("Use one or two pitches")
    ok = (arm.L+step < arm.N) & (arm.U+step < arm.N)
    l, u = arm.L[ok], arm.U[ok]
    start, stop = states[:, ok], states[:, arm.INDEX[l+step, u+step]]
    common = stop.conj()*start
    # i*(S swap_right - swap_left S)/2, with a fair choice of order and sign.
    right, left = arm.N-step-1, step-1
    x = states[:, arm.INDEX[swap(right, l), swap(right, u)]]
    y = states[:, arm.INDEX[swap(left, l+step), swap(left, u+step)]]
    edge = .5j*(np.sum(stop.conj()*x, axis=1)-np.sum(y.conj()*start, axis=1))
    electric = -1j*np.sum(common*(1-2*(l % 2)), axis=1)
    return common.sum(axis=1), edge, electric


def panel(states, step, rng):
    shift, edge, electric = ports(states, step)
    scores = np.concatenate((shift[[ORDER, ORDER+TICKS]], edge, electric))
    return rng.binomial(SHOTS, (1+np.array([scores.real, scores.imag]))/2).tolist()


def read(counts, step):
    raw = np.asarray(counts)
    if (step not in (1, 2) or raw.shape != (2, 2+2*len(W)) or raw.dtype.kind not in "iu"
            or raw.min() < 0 or raw.max() > SHOTS):
        raise ValueError("Invalid pair counts")
    x, y = 2.*raw/SHOTS-1
    z = x+1j*y
    delta = z[1]-z[0]
    edge, field = z[2:].reshape(2, -1)@W
    residual = delta-edge
    error = 2*EPS+RADIUS
    lo, hi = -.25, .25
    for a, b in zip((residual.real, residual.imag), (field.real, field.imag), strict=True):
        if step == 2:
            if abs(a) > error:
                raise ValueError("Unexplained translation")
            continue
        if abs(b) <= RADIUS:
            raise ValueError("Unresolved field witness")
        limits = [(a+i*error)/(b+j*RADIUS) for i in (-1, 1) for j in (-1, 1)]
        lo, hi = max(lo, min(limits)), min(hi, max(limits))
    if lo > hi:
        raise ValueError("Incompatible translation readings")

    def pair(t):
        return [t.real, t.imag]

    return dict(change=pair(delta), ends=pair(edge), remainder=pair(residual),
                field=pair(field), decrement=[lo, hi] if step == 1 else None)


@cache
def cyclic(contact):
    """Exact cyclicity over the rationals via the same integer operator modulo a prime."""
    if contact not in (1., .5):
        raise ValueError("Certificate only covers the two enrolled gains")
    # Build 12H directly from integer electric decrements and exchange weights.
    l, u = arm.L, arm.U
    rows, cols, coeff = [], [], []
    diag = -(l % 2)
    for i in range(arm.N-1):
        other = arm.INDEX[swap(i, l), swap(i, u)]
        active = np.flatnonzero(other != np.arange(len(l)))
        gain = np.where((np.minimum(l, u) == i) & (np.maximum(l, u) == i+1),
                        int(6*contact), 6)
        diag[active] += gain[active]
        rows.extend(active)
        cols.extend(other[active])
        coeff.extend(-gain[active])
    n = len(l)
    a = coo_matrix((np.array(coeff, dtype=np.int64), (rows, cols)), shape=(n, n)).tocsr()
    a.setdiag(diag)
    if (a-a.T).nnz or abs(a-12*arm.generator(contact)).max() > 1e-12:
        raise ArithmeticError("Two-stock operator mismatch")
    p = 1000003
    v = np.zeros(n, dtype=np.int64)
    v[arm.INDEX[22, 2]] = 1
    previous, inverse = np.zeros_like(v), 1
    for k in range(n):
        d = int(v@v) % p
        if d == 0:
            raise ArithmeticError(f"Zero modular norm at {k}")
        y = a@v
        b = d*inverse % p
        inverse = pow(d, -1, p)
        c = (int(v@y) % p)*inverse % p
        previous, v = v, (y-c*v-b*previous) % p
    if np.any(v):
        raise ArithmeticError("Nonzero final residual")
    return dict(order=n, final_norm=d, prime=p)


def run():
    result = []
    for i, (r, contact) in enumerate(CASES):
        parked = i == len(CASES)-1
        states = history(r, contact, parked)
        rng = np.random.default_rng(26612663+i)
        data = dict(r=r, contact=contact, parked=parked)
        for step in (1, 2):
            counts = panel(states, step, rng)
            data[str(step)] = dict(counts=counts, **read(counts, step))
        result.append(data)
    return result


if __name__ == "__main__":
    print(json.dumps(dict(records=run(), radius=RADIUS, sign=EPS,
                          cyclic=[cyclic(g) for g in (1., .5)]), allow_nan=False))
