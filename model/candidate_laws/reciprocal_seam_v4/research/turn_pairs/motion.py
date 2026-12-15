"""One more lower on a filled reference. Interfere two launches on the same clock."""

from math import atan2, cos, log, pi, sqrt

import numpy as np
from scipy.linalg import block_diag, eigh

from . import law

ZERO = (0., 0., 0.)
FIT = ((pi/2, 0., 0.), (pi, pi, 0.))
DIAGONAL = (pi/2, pi/2, 0.)
HOLD = (-pi/2, pi/2, pi/2)
STOP = 11
TIMES = (1, 128)
PHASES = (1, -1, -1j, 1j)


def empty(h):
    """The complement of the occupied subspace at half filling."""
    _, u = eigh(h)
    y = u[:, len(u)//2:]
    return y @ y.conj().T


def finger():
    v = law.light(finite=True)[:, 0]
    return np.r_[v, 0*v]


def records(p, stops=TIMES, **kwargs):
    """Try to load an ordinary first-rail port. Keep the refused probability."""
    ports = [law.operator(x, **kwargs) for x in (ZERO, p)]
    q = block_diag(*(empty(h) for h in ports))
    v = finger()
    readers = np.array([np.r_[v, z*v] for z in PHASES])/sqrt(2)
    x = q @ readers[0]
    success = float(np.vdot(x, x).real)
    e, u = eigh(block_diag(*ports))
    initial = u.conj().T @ x/sqrt(success)
    base = 1-np.sum(readers.conj()*(q @ readers.T).T, axis=1).real
    rows = []
    for t in stops:
        y = u @ (np.exp(-1j*e*t)*initial)
        r = base+abs(readers.conj() @ y)**2
        if min(r) < -1e-10 or max(r) > 1+1e-10:
            raise ValueError("Invalid occupied port")
        rows.append(np.clip(r, 0., 1.).tolist())
    return dict(pitch=p, success=success, times=stops, rates=rows, reference=base.tolist())


def phase(counts, n, error):
    """Enclose the angle of both quadrature differences by a disk."""
    x, y = np.asarray(counts).reshape(2, 2) @ np.array([1., -1.])/n
    radius = 2*sqrt(2)*error
    length = sqrt(x*x+y*y)
    if radius >= length:
        raise ValueError("The launch has no resolved interference")
    return atan2(y, x), float(np.arcsin(radius/length))


def frequency(hits, n, error):
    """The first count selects the positive branch below pi. Require one winding."""
    if TIMES[0] != 1:
        raise ValueError("Missing unit clock")
    a, d = phase(hits[0], n, error)
    b, e = phase(hits[1], n, error)
    if not d < a < pi-d:
        raise ValueError("The principal branch is unresolved")
    intervals = []
    t = TIMES[1]
    for k in range(t+1):
        lo = max(a-d, (b+2*pi*k-e)/t)
        hi = min(a+d, (b+2*pi*k+e)/t)
        if lo <= hi:
            intervals.append((lo, hi))
    if len(intervals) != 1:
        raise ValueError("Missing or ambiguous long-clock reading")
    return intervals[0]


def fit(frequencies):
    """Recover both coefficients with no input from a store or an absolute phase."""
    (a, b), (x, y) = frequencies
    i, j = map(law.steps, FIT)
    det = (j*a-i*y, j*b-i*x)
    num = (i*x*x-j*b*b, i*y*y-j*a*a)
    if min(*num, *det) <= 0:
        raise ValueError("Positive rest energy unresolved")
    m = (num[0]/(2*det[1]), num[1]/(2*det[0]))
    c2 = tuple((d*d+2*r*d)/i for d, r in zip((a, b), m, strict=True))
    return dict(rest=m, speed2=c2, inertia=(m[0]/c2[1], m[1]/c2[0]))


def spin(hand=1, **kwargs):
    """Bare single input on the diagonal launch. Compare a different spin port."""
    h = law.operator(tuple(hand*z for z in DIAGONAL), **kwargs)
    q = empty(h)
    x = q @ finger()
    y = x/np.linalg.norm(x)
    w = law.light(finite=True).sum(axis=1)/sqrt(2)
    port = np.r_[0*w, w]
    ref = 1-float(np.vdot(port, q @ port).real)
    return dict(reference=ref, occupied=ref+float(abs(np.vdot(port, y))**2))


def forecast(model, t):
    (l, h), (a, b) = model["rest"], model["speed2"]
    k = law.steps(HOLD)
    lo, hi = sqrt(l*l+a*k), sqrt(h*h+b*k)
    # Ratios include the unknown occupied contribution of the reference.
    s0, s1 = (1+l/hi)/2, (1+h/lo)/2
    d0, d1 = lo-h, hi-l
    # Lipschitz bound around the midpoint for the phase cosine.
    c = cos(t*(d0+d1)/2)
    radius = t*(d1-d0)/2
    return dict(frequency=(d0, d1),
                arrival=(1-s1/(1+s1)*(1-c+radius), 1-s0/(1+s0)*(1-c-radius)),
                reference=(s0, s1), occupied=((5+s0)/6, (5+s1)/6),
                opposite=((1+2*s0)/3, (1+2*s1)/3))


def sample(trials=2_000_000, seed=653, risk=.01, **kwargs):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    error = sqrt(log(2*20/risk)/(2*trials))+1e-10
    fit_rows, frequencies = [], []
    for p in FIT:
        r = records(p, **kwargs)
        k = rng.binomial(trials, r["rates"])
        fit_rows.append(dict(**r, hits=k.tolist()))
        frequencies.append(frequency(k, trials, error))
    model = fit(frequencies)
    expected = forecast(model, STOP)
    return dict(trials=trials, seed=seed, risk=risk, error=error, inputs=fit_rows,
                frequencies=frequencies, model=model, pitch=HOLD, count=STOP,
                prediction=expected)
