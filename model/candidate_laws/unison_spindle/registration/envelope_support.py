"""Outward support of a common triplet rate and a common doublet phase."""
from functools import lru_cache
import heapq
import math

from flint import acb, acb_poly, arb, ctx
import numpy as np

BITS = 112
BUDGET = 4096
WIDTH = .00075


def up(x):
    """Round a ball out and check the conversion to binary64."""
    y = math.nextafter(float(x.upper()), math.inf)
    if not math.isfinite(y) or not x <= arb(y):
        raise ArithmeticError('uncertain upper endpoint')
    return y


def down(x):
    return -up(-x)


def bounds(x):
    return [down(x), up(x)]


def norm(v):
    return sum((arb(float(x))**2 for x in v), arb(0)).sqrt()


def dot(v, u):
    return sum((arb(float(x))*float(y) for x, y in zip(v, u, strict=True)), arb(0))


def rows(a, c):
    if (a.ndim != 2 or not a.shape[1] or c.shape != (len(a),)
            or not len(a) or not np.isfinite(a).all() or not np.isfinite(c).all()):
        raise ValueError('bad amplitudes')
    result = []
    for line, high in zip(a, c, strict=True):
        t = [acb(complex(v)) for v in np.trim_zeros(line, 'b')]
        b = acb(complex(high))
        base = sum((abs(v)**2 for v in t), abs(b)**2)
        result.append((t, b, base))
    return result


def fourier(data, weights):
    """Real D and complex Q in positive powers of exp(ix)."""
    size = 1+max(len(t) for t, _, _ in data)
    d, q = [acb(0)]*size, [acb(0)]*size
    for (t, c, base), w in zip(data, weights, strict=True):
        w = arb(float(w))
        d[0] += w*base
        for j, v in enumerate(t):
            factor = w*v.conjugate()
            q[j] += factor*c
            for k in range(j):
                d[j-k] += 2*factor*t[k]
    # At fixed z, differentiate Re(D + 2 exp(-iz) Q) twice.
    # Taking absolute values after collecting harmonics also covers Q = 0.
    m = sum(((abs(v)+2*abs(q[j]))*(j*j) for j, v in enumerate(d)), arb(0))
    return acb_poly(d), acb_poly(q), m.abs_upper()


@lru_cache(maxsize=16384)
def root(i, n, precision):
    return acb(arb(2*i)/n).exp_pi_i()


def circle(n):
    return [(j, (j+1) % n) for j in range(n)]


def enclose(data, weights, tolerance, budget=BUDGET):
    """Return feasible lower and full-circle upper, in raw weight units."""
    if tolerance < 0 or not math.isfinite(tolerance) or not np.isfinite(weights).all():
        raise ValueError('nonfinite support request')
    d, q, m = fourier(data, weights)

    def evaluate(j, n):
        u = root(j, n, ctx.prec)
        return d(u).real+2*abs(q(u))

    # Integer indices at each depth. The last right endpoint is exactly x=0.
    n = 8
    nodes = [evaluate(j, n) for j in range(n)]
    lo = max(down(v) for v in nodes)
    heap = []
    error = m*(2*arb.pi()/n)**2/8
    edges = circle(n)
    if [a for a, _ in edges] != list(range(n)) or any(b != (a+1) % n for a, b in edges):
        raise ValueError('incomplete circle')
    for j, k in edges:
        a, b = nodes[j], nodes[k]
        heapq.heappush(heap, (-up(a.max(b)+error), n, j, a, b))
    for _ in range(budget):
        if -heap[0][0]-lo <= tolerance:
            break
        _, den, j, a, b = heapq.heappop(heap)
        mid = evaluate(2*j+1, 2*den)
        lo = max(lo, down(mid))
        extra = error*(arb(n)/(2*den))**2
        for k, s, t in [(2*j, a, mid), (2*j+1, mid, b)]:
            heapq.heappush(heap, (-up(s.max(t)+extra), 2*den, k, s, t))
    hi = -heap[0][0]
    if hi < lo:
        raise ArithmeticError('invalid support')
    return lo, hi, len(heap)


def mixture(data, steps):
    """Reconstruct a feasible q from binary angles and convex update fractions."""
    value = [b for _, _, b in data]
    polys = [acb_poly(t) for t, _, _ in data]
    for x, z, step in steps:
        if not (0 <= step <= 1 and math.isfinite(x) and math.isfinite(z)):
            raise ValueError('invalid mixture step')
        u, v = acb(0, -x).exp(), acb(0, -z).exp()
        for i, (_, c, _) in enumerate(data):
            atom = abs(polys[i](u)+c*v)**2
            value[i] = (1-arb(step))*value[i]+step*atom
    return value


def diagnostic(data, target, weights, steps, support):
    """Bound true dual gap even when floating residual differs from t-q."""
    q = mixture(data, steps)
    sq, product, error = arb(0), arb(0), arb(0)
    for (t, c, _), v, y, w in zip(data, q, target, weights, strict=True):
        r = arb(float(y))-v
        sq += r*r
        product += float(w)*v
        # Both p and q lie in [0,U], hence |(r-w).(p-q)| <= sum |r-w| U.
        error += abs(r-float(w))*(sum(map(abs, t), abs(c)))**2
    if product > arb(support):
        raise ArithmeticError('mixture exceeds support')
    return sq, up(arb(support)-product+error)
