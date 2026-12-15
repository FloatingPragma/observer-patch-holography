"""Two spin labels on each side of a chain of internal pairs at every address."""

from functools import lru_cache

from mpmath import mp
import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from ....reciprocal_seam.electric import CHARGE_THIRDS

SPIN = np.array([[[0., 1], [1, 0]], [[0., -1j], [1j, 0]], [[1., 0], [0, -1]]])
FIELD = CHARGE_THIRDS[5]**2/PHASE_DENOMINATOR
DEPTHS = (8, 16, 32, 64, 128, 202)


def matrix(n, k=(0., 0., 0.), *, flip=False, bias=0.):
    """Direct generator with the common reference price removed."""
    q = np.sin(k) @ SPIN.reshape(3, 4)
    velocity = RATE/2*np.kron(np.eye(n), q.reshape(2, 2))
    t = (1+np.sum((1-np.cos(k))**2)/2)*np.eye(n)-2*np.eye(n, k=-1)
    if flip:
        t[-1, -1] *= -1
    join = RATE/4*np.kron(t, np.eye(2))
    return np.block([[velocity, join], [join.T, bias*np.eye(2*n)-velocity]])


def profile(n, label):
    x = .5**np.arange(n)
    v = np.kron(x/np.linalg.norm(x), np.eye(2)[label])
    return np.r_[v, 0*v], np.r_[0*v, v.reshape(n, 2)[::-1].ravel()]


def columns(n, d, ctx):
    """Positive left singular values and vectors, before the reversal sign."""
    x = d/2
    for _ in range(ctx.dps):
        y = (d+(2-d*x)*x**(2*n+1))/2
        if x == y:
            break
        x = y
    else:
        raise ArithmeticError("Unresolved end mode")
    yield (2-d*x)*x**n, [x**j-x**(2*n-j) for j in range(n)]
    for k in range(1, n):
        a = ctx.pi*k/n
        for _ in range(12):
            sn, cs = ctx.sin(a), ctx.cos(a)
            gap = 4+d*d-4*d*cs
            err = n*a-k*ctx.pi-ctx.atan(d*sn/(2-d*cs))
            if abs(err) < 16*n*ctx.eps:
                break
            a -= err/(n-(2*d*cs-d*d)/gap)
        else:
            raise ArithmeticError("Unresolved internal wave")
        if not k*ctx.pi < n*a < (k+ctx.mpf(".5"))*ctx.pi:
            raise ArithmeticError("Wrong wave bracket")
        # sin(j a) by its real three-term recursion
        v = [ctx.mpf(0), sn]
        for _ in range(2, n+1):
            v.append(2*cs*v[-1]-v[-2])
        yield ctx.sqrt(gap), v[:0:-1]


@lru_cache(maxsize=32)
def modes(n, pushed=False, digits=150):
    """Project the actual geometric input and both terminal controls."""
    if not isinstance(n, int) or not 8 <= n <= 202 or digits < 100:
        raise ValueError("This solver covers integer depths 8 through 202 at high precision")
    ctx = mp.clone()
    ctx.dps = digits
    theta = ctx.mpf(2)**(-n) if pushed else ctx.mpf(0)
    d = 1+(1-ctx.cos(theta))**2/2
    w = [ctx.mpf(2)**(-j) for j in range(n)]
    norm = ctx.fdot(w, w)
    data = []
    for k, (gap, v) in enumerate(columns(n, d, ctx)):
        length = ctx.fdot(v, v)
        a = ctx.fdot(v, w)
        full = a*a/(norm*length)
        flipped = a*(a-2*v[0])/(norm*length)
        data.append(((-1)**k*ctx.pi/16*gap, full, flipped))
    if abs(sum(row[1] for row in data)-1) > ctx.mpf("1e-80"):
        raise ArithmeticError("Incomplete resolution")
    return ctx, theta, data


def transit(n, multiple=1, *, pushed=False, flip=False, biased=False, digits=150):
    """Signed arrival quadrature on a resonant copy or probability on a biased one."""
    if biased and pushed:
        raise ValueError("The field control is at rest")
    ctx, angle, terms = modes(n, pushed, digits)
    time = multiple*2**n
    kinetic = ctx.pi/8*ctx.sin(angle)
    if biased:
        kinetic = ctx.mpf(CHARGE_THIRDS[5]**2)/(2*PHASE_DENOMINATOR)
    result = ctx.mpf(0)
    for freq, a, changed in terms:
        e = ctx.sqrt(freq**2+kinetic**2)
        result += (changed if flip else a)*freq/e*ctx.sin(e*time)
    # A bias also contributes a common phase that cancels on this detector.
    return float(result**2 if biased else result)
