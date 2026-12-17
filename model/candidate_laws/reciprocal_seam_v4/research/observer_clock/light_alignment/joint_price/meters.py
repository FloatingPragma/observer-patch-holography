"""Electrical, parity and path readouts of the continuous contact experiment."""

from math import log, pi

import numpy as np

from . import bath, ground

# Choose independent runs at each sign setting, increasing all durations together.
LAST = 27
SHOTS = 2**20
SIGN_ERROR = np.sqrt(2*log(2*6*(LAST+1)/.01)/SHOTS)


def electric(line):
    """Four electric acquisitions on fresh trial states, with the oscillator vacuum removed."""
    b, q = line.booking, line.frame
    ops, _ = ground.lowering(q.shape[1], line.cap)
    number = np.zeros_like(b.theta)
    pair = np.zeros_like(number)
    for i, x in enumerate(line.state):
        # The raising part above the cutoff has zero contraction with the lowered part.
        rows = np.column_stack((q, b.shift[:, i]))
        lower = np.vstack((line.lower[i], x))
        raise_ = np.vstack([*(op.T @ x for op in ops), x])
        number += ((rows @ (lower @ lower.T))*rows).sum(axis=1)
        pair += ((rows @ (raise_ @ lower.T))*rows).sum(axis=1)
    lam = 4*np.sin(b.theta/2)**2
    phase = (2*np.arange(4)[:, None]+1)*b.theta
    return lam*(number+pair*np.cos(phase))/(2*bath.CHI*np.sin(b.theta))


def work(line):
    """Reconstruct work without using the eigenvalue or the residual."""
    b, x = line.booking, line.state
    prob = np.sum(x**2, axis=1)
    odd = np.array([np.sum((x-x[flip])**2)/4 for flip in b.flips])
    first, second, third, held = electric(line)
    d = 2*np.cos(b.theta)
    lam = 4*np.sin(b.theta/2)**2
    total = (first+(2-d*d)*second+third)/(2*lam)
    field = bath.CHI*(b.theta/np.sin(b.theta)) @ total
    predict = first+(d*d-1)*(third-second)
    return dict(static=float(prob @ b.static), odd=odd.tolist(), field=float(field),
                total=float(prob @ b.static+2*line.g*odd.sum()+field),
                fourth_error=float(max(abs(predict-held))))


def preparation(b, local):
    """The first location is both roots. Its bare field gives the local launch."""
    offset = -b.shift[:, 0] if local else np.zeros_like(b.theta)
    price = b.static + b.theta @ ((b.shift+offset[:, None])**2)
    return offset, float(price.mean())


def coherent_weight(line, alpha):
    """Lower bound by projecting the coherent launch onto the finite trial state."""
    direction = line.frame.T @ alpha
    ops, _ = ground.lowering(len(direction), line.cap)
    create = sum(k*a.T for k, a in zip(direction, ops, strict=True))
    part = np.zeros(line.state.shape[1])
    part[0] = np.exp(-(alpha@alpha)/2)
    coherent = part.copy()
    for n in range(1, line.cap+1):
        part = (create @ part)/n
        coherent += part
    overlap = abs((line.state @ coherent).sum())/np.sqrt(len(line.state))
    angle = min(1., line.angle)
    return max(0., overlap*np.sqrt(1-angle**2)
               -angle*np.sqrt(max(0., 1-overlap**2)))**2


def weight(line, local):
    if not local:
        return line.overlap
    return coherent_weight(line, preparation(line.booking, True)[0])


def resolution(p, power=LAST):
    """Simultaneous phase width given the overlap bound and signed trial precision."""
    spread = 1-p+2*np.sqrt(2)*SIGN_ERROR
    if not 0 <= spread < p or 3*np.arcsin(spread/p) >= pi:
        raise ValueError("No unique continuation between adjacent durations")
    return float(np.arcsin(spread/p)/2**power)


def decode(values, p, radii=None):
    """Recover the increment on the branch near zero, with forward phases exp(-i E n)."""
    if len(values) != LAST+1:
        raise ValueError("Missing pulse duration")
    if radii is None:
        radii = np.zeros(len(values))
    spread = 1-p+2*np.sqrt(2)*SIGN_ERROR
    error = .5
    estimate = 0.
    for k, (z, r) in enumerate(zip(values, radii, strict=True)):
        if not (np.isfinite(z) and 0 <= r < p-spread
                and p-spread-r <= abs(z) <= 1+2*np.sqrt(2)*SIGN_ERROR+r):
            raise ValueError("Unresolved path coherence")
        angle = np.arcsin((spread+r)/p)
        allowance = (2 if k else 1)*error+angle
        base = estimate*2**k
        correction = np.angle(np.exp(-1j*base)*np.conj(z))
        if allowance >= pi or abs(correction) > allowance:
            raise ValueError("Readings disagree with the isolated line")
        estimate += correction/2**k
        error = angle
    return estimate, error/2**LAST


def signs(density):
    """Twice the sign means obtained by randomizing the local analyser pair."""
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    one = np.eye(2)

    def mean(a, b):
        return float(np.trace(np.kron(a, b) @ density).real)

    # Use a fair choice between the two displayed products in each quadrature.
    left = complex(mean(x, one)+mean(x, z), mean(y, one)+mean(y, z))
    right = complex(mean(one, x)+mean(z, x), mean(one, y)+mean(z, y))
    both = complex(mean(x, x)-mean(y, y), mean(y, x)+mean(x, y))
    return np.array([left, right, both])
